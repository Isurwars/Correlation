/**
 * @file DXACalculator.cpp
 * @brief Native C++23 Dislocation Extraction Algorithm (DXA) for FCC, BCC, and HCP crystals.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/DXACalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/PTMCalculator.hpp"
#include "calculators/order/detail/DxaInternal.hpp"
#include "core/PropertyTable.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace correlation::calculators {

namespace {

using namespace dxa_detail;

const bool DXA_REGISTERED = CalculatorFactory::registerTypeSafe<DXACalculator>("DXACalculator");

[[nodiscard]] DislocationType classifyFccBurgers(double b_sq) noexcept {
  if (std::abs(b_sq - 0.5) < 0.04) {
    return DislocationType::FCC_Perfect_110;
  }
  if (std::abs(b_sq - (1.0 / 6.0)) < 0.025) {
    return DislocationType::FCC_Shockley_112;
  }
  if (std::abs(b_sq - (1.0 / 18.0)) < 0.015) {
    return DislocationType::FCC_StairRod_110;
  }
  if (std::abs(b_sq - (1.0 / 9.0)) < 0.015) {
    return DislocationType::FCC_Hirth_100;
  }
  if (std::abs(b_sq - (1.0 / 3.0)) < 0.03) {
    return DislocationType::FCC_Frank_111;
  }
  return DislocationType::Other;
}

[[nodiscard]] DislocationType classifyBccBurgers(double b_sq) noexcept {
  if (std::abs(b_sq - 0.75) < 0.05) {
    return DislocationType::BCC_Half111;
  }
  if (std::abs(b_sq - 1.0) < 0.06) {
    return DislocationType::BCC_100;
  }
  if (std::abs(b_sq - 2.0) < 0.08) {
    return DislocationType::BCC_110;
  }
  return DislocationType::Other;
}

[[nodiscard]] DislocationType classifyHcpBurgers(const Vec3d &burgers_crystal) noexcept {
  const double bz_abs = std::abs(burgers_crystal[2]);
  const double basal_sq =
      (burgers_crystal[0] * burgers_crystal[0]) + (burgers_crystal[1] * burgers_crystal[1]);
  if (bz_abs < 0.25 && std::abs(basal_sq - 1.0) < 0.12) {
    return DislocationType::HCP_Basal_a;
  }
  if (bz_abs > 1.2 && basal_sq < 0.25) {
    return DislocationType::HCP_Prismatic_c;
  }
  if (bz_abs > 1.2 && basal_sq >= 0.5) {
    return DislocationType::HCP_Pyramidal_ca;
  }
  return DislocationType::Other;
}

struct DxaAnalyzeContext {
  const core::Cell *cell{nullptr};
  const std::vector<std::vector<GoodEdge>> *good_graph{nullptr};
  const std::vector<Quat4d> *aligned_q{nullptr};
  DXACrystalStructure structure{DXACrystalStructure::FCC};
  double lat_a{0.0};
  double d_nn{0.0};
  DXAParams params;
};

void processDefectComponent(const DxaAnalyzeContext &ctx,
                            const std::vector<std::size_t> &comp_atoms, DXAResult &result) {
  const core::Cell &cell = *ctx.cell;
  const SkeletonGraph skel = skeletonizeDefectComponent(cell, comp_atoms, ctx.d_nn);
  const auto chains = decomposeSkeletonChains(skel);
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  std::vector<std::size_t> chain_to_seg(chains.size(), K_NONE);

  for (std::size_t c_idx = 0U; c_idx < chains.size(); ++c_idx) {
    const auto &chain = chains[c_idx];
    if (chain.node_ids.size() < 2U) {
      continue;
    }
    std::vector<math::Vector3<real_t>> pts;
    pts.reserve(chain.node_ids.size());
    for (const std::size_t nid : chain.node_ids) {
      pts.push_back(skel.nodes[nid]);
    }
    smoothPolylinePeriodic(cell, pts, chain.is_closed, ctx.params.line_smoothing_factor,
                           ctx.params.smoothing_iterations);

    const std::size_t mid = pts.size() / 2U;
    const std::size_t prev_i = (mid > 0U) ? (mid - 1U) : 0U;
    const std::size_t next_i = (mid + 1U < pts.size()) ? (mid + 1U) : (pts.size() - 1U);
    const auto tan_r = cell.minimumImage(pts[next_i] - pts[prev_i]);
    const Vec3d tangent{static_cast<double>(tan_r.x()), static_cast<double>(tan_r.y()),
                        static_cast<double>(tan_r.z())};

    const auto b_res =
        integrateSegmentBurgers(cell, result.atom_defect_mask, *ctx.good_graph, *ctx.aligned_q,
                                pts[mid], tangent, ctx.lat_a, ctx.params.max_trial_circuit_size);
    if (!b_res.valid || norm3(b_res.burgers_crystal) < 0.08) {
      continue;
    }

    DislocationSegment seg;
    seg.id = result.segments.size();
    seg.burgers_vector_crystal = b_res.burgers_crystal;
    const Mat3d rot = quatToRotMat(b_res.local_quat);
    const Vec3d b_rot = mulMatVec(rot, b_res.burgers_crystal);
    seg.burgers_vector_spatial = {b_rot[0] * ctx.lat_a, b_rot[1] * ctx.lat_a, b_rot[2] * ctx.lat_a};
    seg.type = DXACalculator::classifyBurgersVector(ctx.structure, seg.burgers_vector_crystal);
    seg.color = DXACalculator::typeColor(seg.type);
    seg.is_closed_loop = chain.is_closed;
    seg.points.reserve(pts.size());
    for (const auto &pt_r : pts) {
      seg.points.push_back({toFloat(pt_r.x()), toFloat(pt_r.y()), toFloat(pt_r.z())});
    }
    for (std::size_t idx = 0U; idx + 1U < pts.size(); ++idx) {
      const auto d_seg = cell.minimumImage(pts[idx + 1U] - pts[idx]);
      seg.length_ang += static_cast<double>(math::norm(d_seg));
    }

    result.total_line_length_ang += seg.length_ang;
    result.length_by_type_ang[seg.type] += seg.length_ang;
    emitSegmentTubes(cell, seg, ctx.params.tube_radius, result.dislocation_tubes);
    chain_to_seg[c_idx] = result.segments.size();
    result.segments.push_back(std::move(seg));
  }

  buildJunctions(skel, chains, chain_to_seg, result.segments, result.junctions);
}

} // namespace

DislocationType
DXACalculator::classifyBurgersVector(DXACrystalStructure structure,
                                     const std::array<double, 3> &burgers_crystal) noexcept {
  const double b_sq = dot3(burgers_crystal, burgers_crystal);
  if (b_sq < 1e-3) {
    return DislocationType::Other;
  }
  if (structure == DXACrystalStructure::FCC) {
    return classifyFccBurgers(b_sq);
  }
  if (structure == DXACrystalStructure::BCC) {
    return classifyBccBurgers(b_sq);
  }
  if (structure == DXACrystalStructure::HCP) {
    return classifyHcpBurgers(burgers_crystal);
  }
  return DislocationType::Other;
}

std::string_view DXACalculator::typeName(DislocationType type) noexcept {
  switch (type) {
  case DislocationType::FCC_Perfect_110:
    return "1/2<110> (Perfect)";
  case DislocationType::FCC_Shockley_112:
    return "1/6<112> (Shockley)";
  case DislocationType::FCC_StairRod_110:
    return "1/6<110> (Stair-rod)";
  case DislocationType::FCC_Hirth_100:
    return "1/3<100> (Hirth)";
  case DislocationType::FCC_Frank_111:
    return "1/3<111> (Frank)";
  case DislocationType::BCC_Half111:
    return "1/2<111>";
  case DislocationType::BCC_100:
    return "<100>";
  case DislocationType::BCC_110:
    return "<110>";
  case DislocationType::HCP_Basal_a:
    return "1/3<11-20> (<a>)";
  case DislocationType::HCP_Pyramidal_ca:
    return "1/3<11-23> (<c+a>)";
  case DislocationType::HCP_Prismatic_c:
    return "<0001> (<c>)";
  case DislocationType::Other:
  default:
    return "Other";
  }
}

std::array<float, 3> DXACalculator::typeColor(DislocationType type) noexcept {
  switch (type) {
  case DislocationType::FCC_Perfect_110:
    return {0.15F, 0.35F, 0.95F}; // Blue
  case DislocationType::FCC_Shockley_112:
    return {0.15F, 0.85F, 0.25F}; // Green
  case DislocationType::FCC_StairRod_110:
    return {0.85F, 0.25F, 0.85F}; // Magenta
  case DislocationType::FCC_Hirth_100:
    return {0.95F, 0.85F, 0.15F}; // Yellow
  case DislocationType::FCC_Frank_111:
    return {0.15F, 0.85F, 0.85F}; // Cyan
  case DislocationType::BCC_Half111:
    return {0.15F, 0.80F, 0.25F}; // Green
  case DislocationType::BCC_100:
    return {0.90F, 0.20F, 0.65F}; // Pink/Magenta
  case DislocationType::BCC_110:
    return {0.15F, 0.45F, 0.95F}; // Blue
  case DislocationType::HCP_Basal_a:
    return {0.15F, 0.80F, 0.30F}; // Green
  case DislocationType::HCP_Pyramidal_ca:
    return {0.95F, 0.55F, 0.15F}; // Orange
  case DislocationType::HCP_Prismatic_c:
    return {0.20F, 0.45F, 0.95F}; // Blue
  case DislocationType::Other:
  default:
    return {0.90F, 0.20F, 0.20F}; // Red
  }
}

DXAResult DXACalculator::analyze(const core::Cell &cell, DXAParams params) {
  DXAResult result;
  const std::size_t n_atoms = cell.atomCount();
  if (n_atoms < 8U) {
    return result;
  }

  PTMParams ptm_params;
  ptm_params.rmsd_cutoff = params.ptm_rmsd_cutoff;
  ptm_params.enable_ico = false;
  ptm_params.enable_sc = false;
  ptm_params.enable_cubic_diamond = false;
  ptm_params.enable_hex_diamond = false;
  const PTMResult ptm = PTMCalculator::calculatePerAtom(cell, ptm_params);

  const DXACrystalStructure structure = (params.crystal_structure == DXACrystalStructure::Auto)
                                            ? detectMajorityStructure(ptm)
                                            : params.crystal_structure;
  const PTMStructureType target_ptm = toPtmType(structure);
  result.detected_structure = structure;
  result.lattice_constant_ang = computeLatticeConstant(ptm, target_ptm, structure);
  if (result.lattice_constant_ang <= 1e-4) {
    return result;
  }

  result.atom_defect_mask.assign(n_atoms, 0U);
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    if (ptm.structure_types[idx] == target_ptm) {
      result.atom_defect_mask[idx] = 0U;
    } else if (structure == DXACrystalStructure::FCC &&
               ptm.structure_types[idx] == PTMStructureType::HCP) {
      result.atom_defect_mask[idx] = 2U; // Stacking fault
      ++result.defect_atom_count;
    } else {
      result.atom_defect_mask[idx] = 1U; // Dislocation core
      ++result.defect_atom_count;
    }
  }

  const double lat_a = result.lattice_constant_ang;
  const double d_nn = nearestNeighborSpacing(structure, lat_a);
  const double nb_cutoff = (structure == DXACrystalStructure::BCC) ? (1.18 * lat_a) : (1.28 * d_nn);
  const auto adj = buildNeighborList(cell, nb_cutoff);
  const auto aligned_q = alignGoodOrientations(ptm, result.atom_defect_mask, adj, structure);
  const auto good_graph =
      buildElasticMappingGraph(cell, result.atom_defect_mask, adj, aligned_q, structure, lat_a);

  const DxaAnalyzeContext ctx{
      .cell = &cell,
      .good_graph = &good_graph,
      .aligned_q = &aligned_q,
      .structure = structure,
      .lat_a = lat_a,
      .d_nn = d_nn,
      .params = params,
  };
  for (const auto &comp_atoms : collectCoreComponents(result.atom_defect_mask, adj)) {
    processDefectComponent(ctx, comp_atoms, result);
  }

  const auto vol_ang3 = static_cast<double>(cell.volume());
  if (vol_ang3 > 1e-6) {
    result.dislocation_density_m2 = (result.total_line_length_ang / vol_ang3) * 1.0e20;
  }
  return result;
}

DXAResult DXACalculator::analyzeAndWriteProperties(core::Cell &cell, DXAParams params) {
  DXAResult res = analyze(cell, params);
  if (res.atom_defect_mask.size() == cell.atomCount()) {
    auto &col =
        cell.properties().addColumn("dxa.defect_mask", core::PropertyType::UInt8, cell.atomCount());
    const auto span = col.asUInt8();
    std::ranges::copy(res.atom_defect_mask, span.begin());
  }
  return res;
}

void DXACalculator::calculateFrame(analysis::DistributionFunctions &dists,
                                   const analysis::AnalysisSettings & /*settings*/) const {
  const DXAResult res = analyze(dists.cell());
  analysis::Histogram hist;
  hist.title = "Dislocation Line Length by Burgers Family";
  hist.x_label = "Dislocation Type";
  hist.x_unit = "type";
  hist.y_label = "Line Length";
  hist.y_unit = "A";
  constexpr std::size_t K_NUM_TYPES = 12U;
  hist.bins.resize(K_NUM_TYPES);
  std::vector<real_t> lengths(K_NUM_TYPES, static_cast<real_t>(0.0));
  for (std::size_t idx = 0U; idx < K_NUM_TYPES; ++idx) {
    hist.bins[idx] = static_cast<real_t>(idx);
    const auto d_type = static_cast<DislocationType>(idx);
    if (const auto iter = res.length_by_type_ang.find(d_type);
        iter != res.length_by_type_ang.end()) {
      lengths[idx] = static_cast<real_t>(iter->second);
    }
  }
  hist.partials["Total"] = std::move(lengths);
  dists.addHistogram("DXA", std::move(hist));
}

} // namespace correlation::calculators
