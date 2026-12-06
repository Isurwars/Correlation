/**
 * @file VoronoiCalculator.cpp
 * @brief Implementation of the Voronoi Tessellation calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/VoronoiCalculator.hpp"
#include "c_loops.hh"
#include "calculators/CalculatorFactory.hpp"
#include "cell.hh"
#include "container_prd.hh"
#include "math/Constants.hpp"
#include "math/Precision.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#include <utility>
#include <vector>

namespace correlation::calculators {

namespace {
// Static registration of the calculator in the factory
const bool REGISTERED = CalculatorFactory::registerTypeSafe<VoronoiCalculator>("VoronoiCalculator");

struct TopologyScratch {
  std::vector<double> face_areas_double;
  std::vector<int> face_verts;
  std::vector<double> pts;
};

/**
 * @brief Evaluates face topology and polyhedral signature of a single Voronoi cell.
 * @param[in] voro_cell Computed voronoi cell object.
 * @param[in,out] scratch Reusable per-worker scratch buffers.
 * @return Pair containing the count of significant faces and the polyhedral signature string.
 */
std::pair<int, std::string> processCellTopology(voro::voronoicell &voro_cell,
                                                TopologyScratch &scratch) {
  auto &face_areas_double = scratch.face_areas_double;
  auto &face_verts = scratch.face_verts;
  auto &pts = scratch.pts;

  voro_cell.face_areas(face_areas_double);
  voro_cell.face_vertices(face_verts);
  voro_cell.vertices(pts);

  int n_3 = 0;
  int n_4 = 0;
  int n_5 = 0;
  int n_6 = 0;
  int significant_faces = 0;

  constexpr auto MIN_FACE_AREA = static_cast<real_t>(0.01);
  constexpr auto MIN_EDGE_LEN_SQ = static_cast<real_t>(1e-6); // 1e-3 A edge length threshold

  size_t v_idx = 0;
  size_t face_i = 0;
  while (v_idx < face_verts.size()) {
    int const num_face_vertices = face_verts[v_idx];
    real_t const area = (face_i < face_areas_double.size())
                            ? static_cast<real_t>(face_areas_double[face_i])
                            : static_cast<real_t>(0.0);
    face_i++;

    if (area < MIN_FACE_AREA) {
      v_idx += num_face_vertices + 1;
      continue;
    }

    // Count non-parasitic edges
    int parasitic_edges = 0;
    for (int edge_idx = 0; edge_idx < num_face_vertices; ++edge_idx) {
      auto const vert_idx1 = static_cast<size_t>(face_verts[v_idx + 1 + edge_idx]);
      auto const vert_idx2 =
          static_cast<size_t>(face_verts[v_idx + 1 + ((edge_idx + 1) % num_face_vertices)]);
      const auto dist_x = static_cast<real_t>(pts[3 * vert_idx1] - pts[3 * vert_idx2]);
      const auto dist_y = static_cast<real_t>(pts[3 * vert_idx1 + 1] - pts[3 * vert_idx2 + 1]);
      const auto dist_z = static_cast<real_t>(pts[3 * vert_idx1 + 2] - pts[3 * vert_idx2 + 2]);
      if (dist_x * dist_x + dist_y * dist_y + dist_z * dist_z < MIN_EDGE_LEN_SQ) {
        parasitic_edges++;
      }
    }

    int const clean_order = num_face_vertices - parasitic_edges;
    if (clean_order >= 3) {
      significant_faces++;
    }
    switch (clean_order) {
    case 3:
      ++n_3;
      break;
    case 4:
      ++n_4;
      break;
    case 5:
      ++n_5;
      break;
    case 6:
      ++n_6;
      break;
    default:
      break;
    }

    v_idx += num_face_vertices + 1;
  }

  return {significant_faces, std::format("({}, {}, {}, {})", n_3, n_4, n_5, n_6)};
}

struct AlignedBoxParameters {
  double box_x{0.0};
  double box_xy{0.0};
  double box_y{0.0};
  double box_xz{0.0};
  double box_yz{0.0};
  double box_z{0.0};
};

[[nodiscard]] AlignedBoxParameters
extractAlignedBoxParameters(const correlation::math::Matrix3<real_t> &lattice) {
  constexpr double K_EPS = 1e-9;
  const correlation::math::Vector3<double> vec_a{
      static_cast<double>(lattice[0].x()),
      static_cast<double>(lattice[0].y()),
      static_cast<double>(lattice[0].z()),
  };
  const correlation::math::Vector3<double> vec_b{
      static_cast<double>(lattice[1].x()),
      static_cast<double>(lattice[1].y()),
      static_cast<double>(lattice[1].z()),
  };
  const correlation::math::Vector3<double> vec_c{
      static_cast<double>(lattice[2].x()),
      static_cast<double>(lattice[2].y()),
      static_cast<double>(lattice[2].z()),
  };

  // Gram-Schmidt QR alignment in double precision into Voro++ upper-triangular periodic box.
  const double box_x = correlation::math::norm(vec_a);
  if (box_x <= K_EPS) {
    throw std::runtime_error("Invalid or degenerate lattice vector a for Voronoi calculation.");
  }
  const auto q_1 = vec_a / box_x;

  const double box_xy = correlation::math::dot(q_1, vec_b);
  const auto b_perp = vec_b - (q_1 * box_xy);
  const double box_y = correlation::math::norm(b_perp);
  if (box_y <= K_EPS) {
    throw std::runtime_error("Invalid or degenerate lattice vector b for Voronoi calculation.");
  }
  const auto q_2 = b_perp / box_y;

  const auto q_3 = correlation::math::cross(q_1, q_2);
  const double box_xz = correlation::math::dot(vec_c, q_1);
  const double box_yz = correlation::math::dot(vec_c, q_2);
  const double box_z = std::abs(correlation::math::dot(vec_c, q_3));
  if (box_z <= K_EPS) {
    throw std::runtime_error("Invalid or degenerate lattice vector c for Voronoi calculation.");
  }

  return AlignedBoxParameters{
      .box_x = box_x,
      .box_xy = box_xy,
      .box_y = box_y,
      .box_xz = box_xz,
      .box_yz = box_yz,
      .box_z = box_z,
  };
}

[[nodiscard]] std::array<double, 3>
computeSingleAlignedPosition(const correlation::math::Vector3<real_t> &pos_r,
                             const correlation::math::Matrix3<double> &inv_lattice_d,
                             const AlignedBoxParameters &box) {
  const correlation::math::Vector3<double> pos_d{
      static_cast<double>(pos_r.x()),
      static_cast<double>(pos_r.y()),
      static_cast<double>(pos_r.z()),
  };
  auto frac = inv_lattice_d * pos_d;
  frac.x() -= std::floor(frac.x());
  frac.y() -= std::floor(frac.y());
  frac.z() -= std::floor(frac.z());
  if (frac.x() >= 1.0 || frac.x() < 0.0) {
    frac.x() = 0.0;
  }
  if (frac.y() >= 1.0 || frac.y() < 0.0) {
    frac.y() = 0.0;
  }
  if (frac.z() >= 1.0 || frac.z() < 0.0) {
    frac.z() = 0.0;
  }

  const double align_x = frac.x() * box.box_x + frac.y() * box.box_xy + frac.z() * box.box_xz;
  const double align_y = frac.y() * box.box_y + frac.z() * box.box_yz;
  const double align_z = frac.z() * box.box_z;
  return {align_x, align_y, align_z};
}

[[nodiscard]] std::vector<std::array<double, 3>>
computeAlignedPositions(std::span<const correlation::core::Atom> atoms,
                        const correlation::math::Matrix3<real_t> &lattice,
                        const AlignedBoxParameters &box) {
  const correlation::math::Matrix3<double> lattice_d{
      correlation::math::Vector3<double>{static_cast<double>(lattice[0].x()),
                                         static_cast<double>(lattice[0].y()),
                                         static_cast<double>(lattice[0].z())},
      correlation::math::Vector3<double>{static_cast<double>(lattice[1].x()),
                                         static_cast<double>(lattice[1].y()),
                                         static_cast<double>(lattice[1].z())},
      correlation::math::Vector3<double>{static_cast<double>(lattice[2].x()),
                                         static_cast<double>(lattice[2].y()),
                                         static_cast<double>(lattice[2].z())},
  };
  const correlation::math::Matrix3<double> inv_lattice_d = correlation::math::invert(lattice_d);
  std::vector<std::array<double, 3>> aligned_positions(atoms.size());
  for (size_t i = 0; i < atoms.size(); ++i) {
    aligned_positions[i] = computeSingleAlignedPosition(atoms[i].position(), inv_lattice_d, box);
  }
  return aligned_positions;
}

struct VoronoiParticleSlot {
  int ijk;
  int q_idx;
  int bx;
  int by;
  int bz;
};

template <typename ContainerT>
void extractVoronoiCellDataParallel(ContainerT &con, size_t num_atoms, std::vector<real_t> &volumes,
                                    std::vector<real_t> &sphericities,
                                    std::vector<int> &coordinations,
                                    std::vector<std::string> &signatures) {
  // Materialize all periodic image blocks upfront so parallel voro_compute workers are strictly
  // read-only on the container.
  con.create_all_images();

  std::vector<VoronoiParticleSlot> slots;
  slots.reserve(num_atoms);
  voro::c_loop_all_periodic loop(con);
  if (loop.start()) {
    for (bool first = true; first || loop.inc(); first = false) {
      slots.push_back(VoronoiParticleSlot{
          .ijk = loop.ijk,
          .q_idx = loop.q,
          .bx = loop.i,
          .by = loop.j,
          .bz = loop.k,
      });
    }
  }

  // Each TBB worker owns its own voro_compute<ContainerT> and voronoicell, writing only to
  // disjoint pid slots.
  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, slots.size()), [&](const tbb::blocked_range<size_t> &range) {
        voro::voro_compute<ContainerT> local_vc(con, 2 * con.nx + 1, 2 * con.ey + 1,
                                                2 * con.ez + 1);
        voro::voronoicell voro_cell;
        TopologyScratch scratch;
        for (size_t idx = range.begin(); idx != range.end(); ++idx) {
          const auto &slot = slots[idx];
          if (!local_vc.compute_cell(voro_cell, slot.ijk, slot.q_idx, slot.bx, slot.by, slot.bz)) {
            continue;
          }
          const int pid = con.id[slot.ijk][slot.q_idx];
          if (pid < 0 || std::cmp_greater_equal(pid, num_atoms)) {
            continue;
          }

          const auto vol = static_cast<real_t>(voro_cell.volume());
          const auto area = static_cast<real_t>(voro_cell.surface_area());
          const real_t sphericity =
              (area > static_cast<real_t>(1e-9))
                  ? static_cast<real_t>(std::pow(correlation::math::PI, 1.0 / 3.0) *
                                        std::pow(6.0 * vol, 2.0 / 3.0)) /
                        area
                  : static_cast<real_t>(0.0);

          auto [significant_faces, signature] = processCellTopology(voro_cell, scratch);

          volumes[pid] = vol;
          sphericities[pid] = sphericity;
          coordinations[pid] = significant_faces;
          signatures[pid] = std::move(signature);
        }
      });
}

[[nodiscard]] double lookupAtomicRadius(std::string_view symbol) noexcept {
  if (const auto *elem = correlation::physics::detail::find(symbol);
      elem != nullptr && elem->radius > static_cast<real_t>(0.0)) {
    return static_cast<double>(elem->radius);
  }
  return 1.0;
}

} // namespace

void VoronoiCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions &dists,
    const correlation::analysis::AnalysisSettings &settings) const {
  auto hists = calculate(dists.cell(), dists.neighbors(), settings.use_radical_voronoi);
  for (auto &[name, hist] : hists) {
    dists.addHistogram(name, std::move(hist));
  }
}

// ---------------------------------------------------------------------------
// computeVoronoiCells — validation, coordinate mapping, voro++ computation
// ---------------------------------------------------------------------------
VoronoiCalculator::CellData
VoronoiCalculator::computeVoronoiCells(const correlation::core::Cell &cell, bool use_radical) {
  const auto &atoms = cell.atoms();
  size_t const num_atoms = atoms.size();
  if (num_atoms == 0) {
    throw std::invalid_argument("Cannot calculate Voronoi Tessellation for an empty cell.");
  }

  const auto &lattice = cell.latticeVectors();
  real_t const volume = cell.volume();
  if (volume <= 1e-9) {
    throw std::logic_error("Cell volume must be positive and finite.");
  }

  const auto box = extractAlignedBoxParameters(lattice);
  const auto aligned_positions = computeAlignedPositions(atoms, lattice, box);

  // Dynamic grid estimator (aim for ~6 particles per grid block)
  const auto optimal_block_vol =
      static_cast<real_t>(6.0 / (static_cast<real_t>(num_atoms) / volume));
  real_t const block_side = std::max(static_cast<real_t>(1.0), std::cbrt(optimal_block_vol));
  int const block_nx = std::max(1, static_cast<int>(std::round(box.box_x / block_side)));
  int const block_ny = std::max(1, static_cast<int>(std::round(box.box_y / block_side)));
  int const block_nz = std::max(1, static_cast<int>(std::round(box.box_z / block_side)));

  CellData data;
  data.volumes.assign(num_atoms, 0.0);
  data.sphericities.assign(num_atoms, 0.0);
  data.coordination_numbers.assign(num_atoms, 0);
  data.signatures.assign(num_atoms, "");

  if (use_radical) {
    // Polydisperse Radical (Laguerre / Power) Voronoi weighted by covalent radii.
    voro::container_periodic_poly con(box.box_x, box.box_xy, box.box_y, box.box_xz, box.box_yz,
                                      box.box_z, block_nx, block_ny, block_nz, 8);
    voro::particle_order order(static_cast<int>(num_atoms));
    for (size_t i = 0; i < num_atoms; ++i) {
      const double radius = lookupAtomicRadius(atoms[i].element().symbol);
      con.put(order, static_cast<int>(i), aligned_positions[i][0], aligned_positions[i][1],
              aligned_positions[i][2], radius);
    }
    extractVoronoiCellDataParallel(con, num_atoms, data.volumes, data.sphericities,
                                   data.coordination_numbers, data.signatures);
  } else {
    voro::container_periodic con(box.box_x, box.box_xy, box.box_y, box.box_xz, box.box_yz,
                                 box.box_z, block_nx, block_ny, block_nz, 8);
    voro::particle_order order(static_cast<int>(num_atoms));
    for (size_t i = 0; i < num_atoms; ++i) {
      con.put(order, static_cast<int>(i), aligned_positions[i][0], aligned_positions[i][1],
              aligned_positions[i][2]);
    }
    extractVoronoiCellDataParallel(con, num_atoms, data.volumes, data.sphericities,
                                   data.coordination_numbers, data.signatures);
  }

  return data;
}

// ---------------------------------------------------------------------------
// buildSignatureMap — count, sort, and describe polyhedral signatures
// ---------------------------------------------------------------------------
std::pair<std::vector<std::pair<std::string, int>>, std::string>
VoronoiCalculator::buildSignatureMap(const std::vector<std::string> &signatures) {
  std::map<std::string, int> counts;
  for (const auto &sig : signatures) {
    if (!sig.empty()) {
      counts[sig]++;
    }
  }

  std::vector<std::pair<std::string, int>> sorted(counts.begin(), counts.end());
  std::ranges::sort(sorted, [](const auto &frst, const auto &secnd) {
    if (frst.second != secnd.second) {
      return frst.second > secnd.second;
    }
    return frst.first < secnd.first;
  });

  std::string desc = "Polyhedral signature frequencies:\n";
  for (size_t i = 0; i < sorted.size(); ++i) {
    desc += std::format("  {}: {} (count: {})\n", i, sorted[i].first, sorted[i].second);
  }

  return {sorted, desc};
}

// ---------------------------------------------------------------------------
// makeHistogram — factory for initialised Histogram objects
// ---------------------------------------------------------------------------
correlation::analysis::Histogram
VoronoiCalculator::makeHistogram(const std::string &title, const std::string &x_label,
                                 const std::string &y_label, const std::string &x_unit,
                                 const std::string &y_unit, const std::string &description,
                                 const std::string &file_suffix, const std::vector<real_t> &bins,
                                 const std::vector<std::string> &element_symbols) {
  correlation::analysis::Histogram hist;
  hist.title = title;
  hist.x_label = x_label;
  hist.y_label = y_label;
  hist.x_unit = x_unit;
  hist.y_unit = y_unit;
  hist.description = description;
  hist.file_suffix = file_suffix;
  hist.bins = bins;

  size_t const num_bins = bins.size();
  for (const auto &sym : element_symbols) {
    hist.partials[sym].assign(num_bins, 0.0);
  }
  hist.partials["Total"].assign(num_bins, 0.0);

  return hist;
}

// ---------------------------------------------------------------------------
// populateHistogram — bin numeric per-atom values into a histogram
// ---------------------------------------------------------------------------
void VoronoiCalculator::populateHistogram(correlation::analysis::Histogram &hist,
                                          const BinRange &range, const std::vector<real_t> &values,
                                          const std::vector<correlation::core::Atom> &atoms) {
  if (range.num_bins == 0 || range.bin_width <= static_cast<real_t>(0.0)) {
    return;
  }
  for (size_t i = 0; i < values.size(); ++i) {
    real_t const val = values[i];
    if (!std::isfinite(val) || val < range.range_min || val > range.range_max) {
      continue;
    }
    auto idx = static_cast<size_t>((val - range.range_min) / range.bin_width);
    if (idx == range.num_bins) {
      idx = range.num_bins - 1;
    }
    if (idx >= range.num_bins) {
      continue;
    }
    const std::string &sym = atoms[i].element().symbol;
    hist.partials[sym][idx] += static_cast<real_t>(1.0);
    hist.partials["Total"][idx] += static_cast<real_t>(1.0);
  }
}

// ---------------------------------------------------------------------------
// calculate — orchestrator
// ---------------------------------------------------------------------------
std::map<std::string, correlation::analysis::Histogram>
VoronoiCalculator::calculate(const correlation::core::Cell &cell,
                             const correlation::analysis::StructureAnalyzer * /*neighbors*/,
                             bool use_radical) {
  // 1. Compute Voronoi tessellation
  CellData data = computeVoronoiCells(cell, use_radical);
  size_t const num_atoms = cell.atoms().size();

  // Unique chemical elements
  std::vector<std::string> element_symbols;
  for (const auto &elem : cell.elements()) {
    element_symbols.push_back(elem.symbol);
  }

  // 2. Build signature map
  auto [sorted_sigs, sig_desc] = buildSignatureMap(data.signatures);
  std::map<std::string, size_t> signature_indices;
  for (size_t i = 0; i < sorted_sigs.size(); ++i) {
    signature_indices[sorted_sigs[i].first] = i;
  }

  // 3. Initialize histograms
  std::map<std::string, correlation::analysis::Histogram> results;

  // 3a. Volume histogram
  real_t max_vol = *std::ranges::max_element(data.volumes);
  if (max_vol <= 0.0) {
    max_vol = 100.0;
  }
  const auto max_vol_range = static_cast<real_t>(max_vol * 1.2);
  size_t const vol_bins = 100;
  real_t const vol_d = max_vol_range / static_cast<real_t>(vol_bins);

  std::vector<real_t> vol_bin_centers(vol_bins);
  for (size_t i = 0; i < vol_bins; ++i) {
    vol_bin_centers[i] = static_cast<real_t>(static_cast<real_t>(i) + 0.5) * vol_d;
  }
  results["voronoi_volume"] =
      makeHistogram("Voronoi Cell Volume Distribution", "Volume", "Probability Density", "Å³",
                    "probability", "Probability distribution of Voronoi cell volumes.", "_vvol",
                    vol_bin_centers, element_symbols);

  // 3b. Sphericity histogram
  size_t const sph_bins = 100;
  real_t const sph_d = static_cast<real_t>(1.0) / static_cast<real_t>(sph_bins);

  std::vector<real_t> sph_bin_centers(sph_bins);
  for (size_t i = 0; i < sph_bins; ++i) {
    sph_bin_centers[i] = static_cast<real_t>(static_cast<real_t>(i) + 0.5) * sph_d;
  }
  results["voronoi_sphericity"] = makeHistogram(
      "Voronoi Cell Sphericity Distribution", "Sphericity", "Probability Density", "dimensionless",
      "probability", "Probability distribution of Voronoi cell sphericities (Psi).", "_vsph",
      sph_bin_centers, element_symbols);

  // 3c. Coordination number histogram
  const int max_cn = *std::ranges::max_element(data.coordination_numbers);
  size_t const cn_bins = std::max(25, max_cn + 2);

  const auto cn_bin_values = [&] {
    std::vector<real_t> values(cn_bins);
    for (size_t i = 0; i < cn_bins; ++i) {
      values[i] = static_cast<real_t>(i);
    }
    return values;
  }();
  results["voronoi_cn"] = makeHistogram(
      "Voronoi Coordination Number Distribution", "Coordination Number", "Probability", "faces",
      "probability", "Probability distribution of Voronoi cell face counts.", "_vcn", cn_bin_values,
      element_symbols);

  // 3d. Signatures histogram
  size_t const sig_bins = std::max(size_t{1}, sorted_sigs.size());

  const auto sig_bin_values = [&] {
    std::vector<real_t> values(sig_bins);
    for (size_t i = 0; i < sig_bins; ++i) {
      values[i] = static_cast<real_t>(i);
    }
    return values;
  }();
  results["voronoi_signatures"] =
      makeHistogram("Voronoi Polyhedral Signatures", "Signature Index", "Probability", "index",
                    "probability", sig_desc, "_vsig", sig_bin_values, element_symbols);

  // 4. Populate histograms
  populateHistogram(results["voronoi_volume"],
                    {
                        .bin_width = vol_d,
                        .num_bins = vol_bins,
                        .range_min = 0.0,
                        .range_max = max_vol_range,
                    },
                    data.volumes, cell.atoms());
  populateHistogram(results["voronoi_sphericity"],
                    {
                        .bin_width = sph_d,
                        .num_bins = sph_bins,
                        .range_min = 0.0,
                        .range_max = 1.0,
                    },
                    data.sphericities, cell.atoms());

  // Coordination numbers — convert to real_t for the shared helper
  std::vector<real_t> cn_as_real;
  cn_as_real.reserve(data.coordination_numbers.size());
  for (int cn_i : data.coordination_numbers) {
    cn_as_real.push_back(static_cast<real_t>(cn_i));
  }
  populateHistogram(results["voronoi_cn"],
                    {
                        .bin_width = 1.0,
                        .num_bins = cn_bins,
                        .range_min = 0.0,
                        .range_max = static_cast<real_t>(cn_bins),
                    },
                    cn_as_real, cell.atoms());

  // Signatures — unique lookup logic, kept inline
  auto &sig_hist = results["voronoi_signatures"];
  for (size_t i = 0; i < num_atoms; ++i) {
    const std::string &sig = data.signatures[i];
    if (sig.empty() || !signature_indices.contains(sig)) {
      continue;
    }
    size_t const idx = signature_indices[sig];
    if (idx >= sig_bins) {
      continue;
    }
    const std::string &sym = cell.atoms()[i].element().symbol;
    sig_hist.partials[sym][idx] += static_cast<real_t>(1.0);
    sig_hist.partials["Total"][idx] += static_cast<real_t>(1.0);
  }

  // 5. Normalize histograms
  const auto factor = static_cast<real_t>(1.0 / static_cast<real_t>(num_atoms));
  for (auto &[name, hist] : results) {
    for (auto &[key, vec] : hist.partials) {
      for (auto &val : vec) {
        val *= factor;
      }
    }
  }

  return results;
}

} // namespace correlation::calculators
