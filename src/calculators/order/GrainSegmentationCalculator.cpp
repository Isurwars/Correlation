/**
 * @file GrainSegmentationCalculator.cpp
 * @brief Implementation of symmetry-reduced quaternion misorientation and grain segmentation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/GrainSegmentationCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/PropertyTable.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <unordered_map>
#include <vector>

namespace correlation::calculators {

namespace {

const bool GRAINS_REGISTERED =
    CalculatorFactory::registerTypeSafe<GrainSegmentationCalculator>("GrainSegmentationCalculator");

using Quat4d = std::array<double, 4>;

[[nodiscard]] Quat4d quatMultiply(const Quat4d &lhs, const Quat4d &rhs) noexcept {
  return {
      (lhs[0] * rhs[0]) - (lhs[1] * rhs[1]) - (lhs[2] * rhs[2]) - (lhs[3] * rhs[3]),
      (lhs[0] * rhs[1]) + (lhs[1] * rhs[0]) + (lhs[2] * rhs[3]) - (lhs[3] * rhs[2]),
      (lhs[0] * rhs[2]) - (lhs[1] * rhs[3]) + (lhs[2] * rhs[0]) + (lhs[3] * rhs[1]),
      (lhs[0] * rhs[3]) + (lhs[1] * rhs[2]) - (lhs[2] * rhs[1]) + (lhs[3] * rhs[0]),
  };
}

[[nodiscard]] Quat4d quatConjugate(const Quat4d &quat) noexcept {
  return {quat[0], -quat[1], -quat[2], -quat[3]};
}

/// 24 proper chiral octahedral symmetry quaternions (cubic crystal group O).
[[nodiscard]] const std::array<Quat4d, 24> &cubicSymmetryGroup() noexcept {
  static const std::array<Quat4d, 24> K_CUBIC = [] {
    const double inv_s2 = 1.0 / std::sqrt(2.0);
    return std::array<Quat4d, 24>{{
        {1, 0, 0, 0},
        {0, 1, 0, 0},
        {0, 0, 1, 0},
        {0, 0, 0, 1},
        {inv_s2, inv_s2, 0, 0},
        {inv_s2, -inv_s2, 0, 0},
        {inv_s2, 0, inv_s2, 0},
        {inv_s2, 0, -inv_s2, 0},
        {inv_s2, 0, 0, inv_s2},
        {inv_s2, 0, 0, -inv_s2},
        {0, inv_s2, inv_s2, 0},
        {0, inv_s2, -inv_s2, 0},
        {0, inv_s2, 0, inv_s2},
        {0, inv_s2, 0, -inv_s2},
        {0, 0, inv_s2, inv_s2},
        {0, 0, inv_s2, -inv_s2},
        {0.5, 0.5, 0.5, 0.5},
        {0.5, 0.5, 0.5, -0.5},
        {0.5, 0.5, -0.5, 0.5},
        {0.5, -0.5, 0.5, 0.5},
        {0.5, 0.5, -0.5, -0.5},
        {0.5, -0.5, 0.5, -0.5},
        {0.5, -0.5, -0.5, 0.5},
        {0.5, -0.5, -0.5, -0.5},
    }};
  }();
  return K_CUBIC;
}

/// 12 proper dihedral D6 symmetry quaternions (hexagonal crystal group).
[[nodiscard]] const std::array<Quat4d, 12> &hexSymmetryGroup() noexcept {
  static const std::array<Quat4d, 12> K_HEX = [] {
    const double s3_2 = 0.5 * std::sqrt(3.0);
    return std::array<Quat4d, 12>{{
        {1, 0, 0, 0},
        {s3_2, 0, 0, 0.5},
        {0.5, 0, 0, s3_2},
        {0, 0, 0, 1},
        {-0.5, 0, 0, s3_2},
        {-s3_2, 0, 0, 0.5},
        {0, 1, 0, 0},
        {0, s3_2, 0.5, 0},
        {0, 0.5, s3_2, 0},
        {0, 0, 1, 0},
        {0, -0.5, s3_2, 0},
        {0, -s3_2, 0.5, 0},
    }};
  }();
  return K_HEX;
}

class GrainUnionFind {
public:
  explicit GrainUnionFind(std::size_t count) : parent_(count) {
    for (std::size_t idx = 0; idx < count; ++idx) {
      parent_[idx] = idx;
    }
  }

  [[nodiscard]] std::size_t find(std::size_t node) noexcept {
    while (parent_[node] != node) {
      parent_[node] = parent_[parent_[node]];
      node = parent_[node];
    }
    return node;
  }

  void unite(std::size_t lhs, std::size_t rhs) noexcept {
    const std::size_t root_a = find(lhs);
    const std::size_t root_b = find(rhs);
    if (root_a != root_b) {
      parent_[root_b] = root_a;
    }
  }

private:
  std::vector<std::size_t> parent_;
};

void uniteGrainNeighbors(const core::Cell &cell, const PTMResult &ptm,
                         const GrainSegmentationParams &params, GrainUnionFind &uf_set) noexcept {
  const auto &atoms = cell.atoms();
  const std::size_t n_atoms = atoms.size();
  const bool has_pbc = cell.volume() > static_cast<real_t>(1e-9);
  const double cut_sq =
      static_cast<double>(params.neighbor_cutoff) * static_cast<double>(params.neighbor_cutoff);

  for (std::size_t idx_i = 0U; idx_i < n_atoms; ++idx_i) {
    const auto type_i = ptm.structure_types[idx_i];
    if (type_i == PTMStructureType::Other) {
      continue;
    }
    const auto &pos_i = atoms[idx_i].position();
    for (std::size_t idx_j = idx_i + 1U; idx_j < n_atoms; ++idx_j) {
      if (ptm.structure_types[idx_j] != type_i) {
        continue;
      }
      const math::Vector3<real_t> raw = atoms[idx_j].position() - pos_i;
      const math::Vector3<real_t> diff = has_pbc ? cell.minimumImage(raw) : raw;
      const auto diff_x = static_cast<double>(diff.x());
      const auto diff_y = static_cast<double>(diff.y());
      const auto diff_z = static_cast<double>(diff.z());
      if ((diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z) > cut_sq) {
        continue;
      }
      const float mis_deg = GrainSegmentationCalculator::computeMisorientationDeg(
          ptm.orientations[idx_i], ptm.orientations[idx_j], type_i);
      if (mis_deg <= params.misorientation_deg) {
        uf_set.unite(idx_i, idx_j);
      }
    }
  }
}

} // namespace

float GrainSegmentationCalculator::computeMisorientationDeg(
    const std::array<float, 4> &quat_a, const std::array<float, 4> &quat_b,
    PTMStructureType structure_type) noexcept {
  const auto normalize_q = [](const std::array<float, 4> &raw) noexcept -> Quat4d {
    const double len = std::sqrt(
        (static_cast<double>(raw[0]) * raw[0]) + (static_cast<double>(raw[1]) * raw[1]) +
        (static_cast<double>(raw[2]) * raw[2]) + (static_cast<double>(raw[3]) * raw[3]));
    if (len <= 1e-12) {
      return {1.0, 0.0, 0.0, 0.0};
    }
    const double inv = 1.0 / len;
    return {raw[0] * inv, raw[1] * inv, raw[2] * inv, raw[3] * inv};
  };
  const Quat4d quat1 = normalize_q(quat_a);
  const Quat4d quat2 = normalize_q(quat_b);
  const Quat4d delta = quatMultiply(quatConjugate(quat1), quat2);

  const auto quat_angle_rad = [](const Quat4d &quat) noexcept -> double {
    const double imag = std::sqrt((quat[1] * quat[1]) + (quat[2] * quat[2]) + (quat[3] * quat[3]));
    return 2.0 * std::atan2(imag, std::abs(quat[0]));
  };

  double min_angle = quat_angle_rad(delta);
  if (structure_type == PTMStructureType::HCP || structure_type == PTMStructureType::HexDiamond) {
    for (const auto &sym : hexSymmetryGroup()) {
      min_angle = std::min(min_angle, quat_angle_rad(quatMultiply(delta, sym)));
    }
  } else if (structure_type == PTMStructureType::FCC || structure_type == PTMStructureType::BCC ||
             structure_type == PTMStructureType::SC ||
             structure_type == PTMStructureType::CubicDiamond) {
    for (const auto &sym : cubicSymmetryGroup()) {
      min_angle = std::min(min_angle, quat_angle_rad(quatMultiply(delta, sym)));
    }
  }

  constexpr double K_RAD_TO_DEG = 57.2957795130823208768;
  return static_cast<float>(min_angle * K_RAD_TO_DEG);
}

void GrainSegmentationCalculator::calculateFrame(
    analysis::DistributionFunctions &dists, const analysis::AnalysisSettings & /*settings*/) const {
  dists.addHistogram("GrainSegmentation", calculate(dists.cell()));
}

GrainSegmentationResult
GrainSegmentationCalculator::calculatePerAtom(const core::Cell &cell,
                                              GrainSegmentationParams params,
                                              const PTMResult *precomputed_ptm) {
  const std::size_t n_atoms = cell.atomCount();
  GrainSegmentationResult result;
  result.grain_ids.assign(n_atoms, 0);
  result.grain_sizes.assign(n_atoms, 0);
  if (n_atoms == 0U) {
    return result;
  }

  PTMResult local_ptm;
  const PTMResult *ptm = precomputed_ptm;
  if (ptm == nullptr) {
    local_ptm = PTMCalculator::calculatePerAtom(cell, params.ptm_params);
    ptm = &local_ptm;
  }

  GrainUnionFind uf_set(n_atoms);
  uniteGrainNeighbors(cell, *ptm, params, uf_set);

  std::unordered_map<std::size_t, std::vector<std::size_t>> clusters;
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    if (ptm->structure_types[idx] != PTMStructureType::Other) {
      clusters[uf_set.find(idx)].push_back(idx);
    }
  }

  std::vector<std::pair<std::size_t, std::vector<std::size_t>>> valid_clusters;
  for (auto &[root, members] : clusters) {
    if (members.size() >= params.min_grain_size) {
      valid_clusters.emplace_back(root, std::move(members));
    }
  }
  std::ranges::sort(valid_clusters, [](const auto &lhs, const auto &rhs) noexcept {
    return lhs.second.size() > rhs.second.size();
  });

  std::int32_t next_id = 1;
  result.grains.reserve(valid_clusters.size());
  for (const auto &[root, members] : valid_clusters) {
    const auto size_i32 = static_cast<std::int32_t>(members.size());
    for (const std::size_t atom_idx : members) {
      result.grain_ids[atom_idx] = next_id;
      result.grain_sizes[atom_idx] = size_i32;
    }
    result.grains.push_back(GrainInfo{
        .grain_id = next_id,
        .atom_count = members.size(),
        .structure_type = ptm->structure_types[root],
        .mean_orientation = ptm->orientations[root],
    });
    ++next_id;
  }

  return result;
}

GrainSegmentationResult
GrainSegmentationCalculator::writeToPropertyTable(core::Cell &cell, GrainSegmentationParams params,
                                                  const PTMResult *precomputed_ptm) {
  auto result = calculatePerAtom(cell, params, precomputed_ptm);
  const std::size_t n_atoms = cell.atomCount();
  auto &props = cell.properties();
  auto &id_col = props.addColumn("grain.id", core::PropertyType::Int32, n_atoms);
  auto &size_col = props.addColumn("grain.size", core::PropertyType::Int32, n_atoms);
  std::ranges::copy(result.grain_ids, id_col.asInt32().begin());
  std::ranges::copy(result.grain_sizes, size_col.asInt32().begin());
  return result;
}

analysis::Histogram GrainSegmentationCalculator::calculate(const core::Cell &cell,
                                                           GrainSegmentationParams params) {
  const auto result = calculatePerAtom(cell, params);
  analysis::Histogram hist;
  hist.title = "Grain Size Distribution";
  hist.x_label = "Grain ID";
  hist.x_unit = "id";
  hist.y_label = "Atom Count";
  hist.y_unit = "atoms";
  const std::size_t n_grains = result.grains.size();
  hist.bins.resize(n_grains);
  std::vector<real_t> counts(n_grains, static_cast<real_t>(0.0));
  for (std::size_t idx = 0U; idx < n_grains; ++idx) {
    hist.bins[idx] = static_cast<real_t>(result.grains[idx].grain_id);
    counts[idx] = static_cast<real_t>(result.grains[idx].atom_count);
  }
  hist.partials["Total"] = std::move(counts);
  return hist;
}

} // namespace correlation::calculators
