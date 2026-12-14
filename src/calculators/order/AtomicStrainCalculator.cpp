/**
 * @file AtomicStrainCalculator.cpp
 * @brief Implementation of local Green-Lagrangian strain, von Mises shear strain, and D^2_min.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/AtomicStrainCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace correlation::calculators {

namespace {

const bool STRAIN_REGISTERED =
    CalculatorFactory::registerTypeSafe<AtomicStrainCalculator>("AtomicStrainCalculator");

using Mat3d = std::array<std::array<double, 3>, 3>;
using Vec3d = std::array<double, 3>;

[[nodiscard]] bool invertMat3d(const Mat3d &mat, Mat3d &inv) noexcept {
  const double c00 = (mat[1][1] * mat[2][2]) - (mat[1][2] * mat[2][1]);
  const double c01 = (mat[1][2] * mat[2][0]) - (mat[1][0] * mat[2][2]);
  const double c02 = (mat[1][0] * mat[2][1]) - (mat[1][1] * mat[2][0]);
  const double det = (mat[0][0] * c00) + (mat[0][1] * c01) + (mat[0][2] * c02);
  if (std::abs(det) <= 1e-10 || !std::isfinite(det)) {
    return false;
  }
  const double inv_det = 1.0 / det;
  inv[0][0] = c00 * inv_det;
  inv[0][1] = ((mat[0][2] * mat[2][1]) - (mat[0][1] * mat[2][2])) * inv_det;
  inv[0][2] = ((mat[0][1] * mat[1][2]) - (mat[0][2] * mat[1][1])) * inv_det;
  inv[1][0] = c01 * inv_det;
  inv[1][1] = ((mat[0][0] * mat[2][2]) - (mat[0][2] * mat[2][0])) * inv_det;
  inv[1][2] = ((mat[0][2] * mat[1][0]) - (mat[0][0] * mat[1][2])) * inv_det;
  inv[2][0] = c02 * inv_det;
  inv[2][1] = ((mat[0][1] * mat[2][0]) - (mat[0][0] * mat[2][1])) * inv_det;
  inv[2][2] = ((mat[0][0] * mat[1][1]) - (mat[0][1] * mat[1][0])) * inv_det;
  return true;
}

[[nodiscard]] Mat3d multiplyMat3d(const Mat3d &lhs, const Mat3d &rhs) noexcept {
  Mat3d out{};
  for (std::size_t row = 0U; row < 3U; ++row) {
    for (std::size_t col = 0U; col < 3U; ++col) {
      out.at(row).at(col) = (lhs.at(row)[0] * rhs[0].at(col)) + (lhs.at(row)[1] * rhs[1].at(col)) +
                            (lhs.at(row)[2] * rhs[2].at(col));
    }
  }
  return out;
}

struct NeighborPairVec {
  Vec3d d_ref{};
  Vec3d d_cur{};
};

void collectNeighborPairs(const core::Cell &ref_cell, const core::Cell &cur_cell,
                          std::size_t atom_idx, double cutoff_sq,
                          std::vector<NeighborPairVec> &pairs) {
  pairs.clear();
  const auto &ref_atoms = ref_cell.atoms();
  const auto &cur_atoms = cur_cell.atoms();
  const auto &ref_pos_i = ref_atoms[atom_idx].position();
  const auto &cur_pos_i = cur_atoms[atom_idx].position();
  const bool ref_pbc = ref_cell.volume() > static_cast<real_t>(1e-9);
  const bool cur_pbc = cur_cell.volume() > static_cast<real_t>(1e-9);

  for (std::size_t idx_j = 0U; idx_j < ref_atoms.size(); ++idx_j) {
    if (idx_j == atom_idx) {
      continue;
    }
    const math::Vector3<real_t> raw_ref = ref_atoms[idx_j].position() - ref_pos_i;
    const math::Vector3<real_t> d_ref = ref_pbc ? ref_cell.minimumImage(raw_ref) : raw_ref;
    const auto ref_x = static_cast<double>(d_ref.x());
    const auto ref_y = static_cast<double>(d_ref.y());
    const auto ref_z = static_cast<double>(d_ref.z());
    const double dist_sq = (ref_x * ref_x) + (ref_y * ref_y) + (ref_z * ref_z);
    if (dist_sq <= 1e-12 || dist_sq > cutoff_sq) {
      continue;
    }
    const math::Vector3<real_t> raw_cur = cur_atoms[idx_j].position() - cur_pos_i;
    const math::Vector3<real_t> d_cur = cur_pbc ? cur_cell.minimumImage(raw_cur) : raw_cur;
    pairs.push_back(NeighborPairVec{
        .d_ref = {ref_x, ref_y, ref_z},
        .d_cur = {static_cast<double>(d_cur.x()), static_cast<double>(d_cur.y()),
                  static_cast<double>(d_cur.z())},
    });
  }
}

void computeAtomStrain(const std::vector<NeighborPairVec> &pairs, std::size_t atom_idx,
                       AtomicStrainResult &result) noexcept {
  if (pairs.size() < 3U) {
    return;
  }

  Mat3d mat_v{};
  Mat3d mat_w{};
  for (const auto &pair : pairs) {
    for (std::size_t row = 0U; row < 3U; ++row) {
      for (std::size_t col = 0U; col < 3U; ++col) {
        mat_v.at(row).at(col) += pair.d_ref.at(row) * pair.d_ref.at(col);
        mat_w.at(row).at(col) += pair.d_cur.at(row) * pair.d_ref.at(col);
      }
    }
  }

  Mat3d inv_v{};
  if (!invertMat3d(mat_v, inv_v)) {
    return;
  }

  // Deformation gradient F = W * V^-1
  const Mat3d def_grad = multiplyMat3d(mat_w, inv_v);

  // Green-Lagrangian strain E = 0.5 * (F^T * F - I)
  Mat3d ft_mat{};
  for (std::size_t row = 0U; row < 3U; ++row) {
    for (std::size_t col = 0U; col < 3U; ++col) {
      ft_mat.at(row).at(col) = def_grad.at(col).at(row);
    }
  }
  const Mat3d ft_f = multiplyMat3d(ft_mat, def_grad);
  const double exx = 0.5 * (ft_f[0][0] - 1.0);
  const double eyy = 0.5 * (ft_f[1][1] - 1.0);
  const double ezz = 0.5 * (ft_f[2][2] - 1.0);
  const double exy = 0.5 * ft_f[0][1];
  const double exz = 0.5 * ft_f[0][2];
  const double eyz = 0.5 * ft_f[1][2];

  const double vol = (exx + eyy + ezz) / 3.0;
  const double diff_xy = exx - eyy;
  const double diff_xz = exx - ezz;
  const double diff_yz = eyy - ezz;
  const double mises_sq = (exy * exy) + (exz * exz) + (eyz * eyz) +
                          (((diff_xy * diff_xy) + (diff_xz * diff_xz) + (diff_yz * diff_yz)) / 6.0);
  const double von_mises = std::sqrt(std::max(mises_sq, 0.0));

  double d2_sum = 0.0;
  for (const auto &pair : pairs) {
    for (std::size_t row = 0U; row < 3U; ++row) {
      const double pred = (def_grad.at(row)[0] * pair.d_ref[0]) +
                          (def_grad.at(row)[1] * pair.d_ref[1]) +
                          (def_grad.at(row)[2] * pair.d_ref[2]);
      const double err = pair.d_cur.at(row) - pred;
      d2_sum += err * err;
    }
  }

  result.strain_tensors[atom_idx] = {static_cast<float>(exx), static_cast<float>(eyy),
                                     static_cast<float>(ezz), static_cast<float>(exy),
                                     static_cast<float>(exz), static_cast<float>(eyz)};
  result.volumetric_strain[atom_idx] = static_cast<float>(vol);
  result.von_mises_strain[atom_idx] = static_cast<float>(von_mises);
  result.d2_min[atom_idx] = static_cast<float>(d2_sum);
  result.valid[atom_idx] = 1U;
}

} // namespace

void AtomicStrainCalculator::calculateTrajectory(
    analysis::DistributionFunctions &dists, const core::Trajectory &traj,
    const analysis::AnalysisSettings & /*settings*/) const {
  if (traj.getFrameCount() < 2U) {
    return;
  }
  const AtomicStrainParams params{};
  dists.addHistogram("AtomicStrain", calculate(traj.getFrame(0U),
                                               traj.getFrame(traj.getFrameCount() - 1U), params));
}

AtomicStrainResult AtomicStrainCalculator::calculatePerAtom(const core::Cell &reference_cell,
                                                            const core::Cell &current_cell,
                                                            AtomicStrainParams params) {
  if (reference_cell.atomCount() != current_cell.atomCount()) {
    throw std::invalid_argument("AtomicStrainCalculator requires matching atom counts");
  }
  if (params.cutoff <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("AtomicStrainCalculator cutoff must be positive");
  }

  const std::size_t n_atoms = reference_cell.atomCount();
  AtomicStrainResult result;
  result.strain_tensors.resize(n_atoms, {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F});
  result.volumetric_strain.resize(n_atoms, 0.0F);
  result.von_mises_strain.resize(n_atoms, 0.0F);
  result.d2_min.resize(n_atoms, 0.0F);
  result.displacements.resize(n_atoms, {0.0F, 0.0F, 0.0F});
  result.valid.resize(n_atoms, 0U);

  if (n_atoms == 0U) {
    return result;
  }

  const double cutoff_sq = static_cast<double>(params.cutoff) * static_cast<double>(params.cutoff);
  const bool cur_pbc = current_cell.volume() > static_cast<real_t>(1e-9);

  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, n_atoms),
                    [&](const tbb::blocked_range<std::size_t> &range) {
                      std::vector<NeighborPairVec> pairs;
                      pairs.reserve(32U);
                      for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
                        const math::Vector3<real_t> raw_disp =
                            current_cell.atoms()[idx].position() -
                            reference_cell.atoms()[idx].position();
                        const math::Vector3<float> disp_f(
                            cur_pbc ? current_cell.minimumImage(raw_disp) : raw_disp);
                        result.displacements[idx] = {disp_f.x(), disp_f.y(), disp_f.z()};
                        collectNeighborPairs(reference_cell, current_cell, idx, cutoff_sq, pairs);
                        computeAtomStrain(pairs, idx, result);
                      }
                    });
  return result;
}

AtomicStrainResult AtomicStrainCalculator::writeToPropertyTable(const core::Cell &reference_cell,
                                                                core::Cell &current_cell,
                                                                AtomicStrainParams params) {
  auto result = calculatePerAtom(reference_cell, current_cell, params);
  const std::size_t n_atoms = current_cell.atomCount();
  auto &props = current_cell.properties();

  auto &tensor_col = props.addColumn("strain.tensor", core::PropertyType::SymTensor6f, n_atoms);
  auto &vol_col = props.addColumn("strain.volumetric", core::PropertyType::Float32, n_atoms);
  auto &vm_col = props.addColumn("strain.von_mises", core::PropertyType::Float32, n_atoms);
  auto &d2_col = props.addColumn("strain.d2min", core::PropertyType::Float32, n_atoms, {}, "A^2");
  auto &disp_col = props.addColumn("displacement", core::PropertyType::Vec3f, n_atoms, {}, "A");

  const auto tensor_dst = tensor_col.asFloat32();
  const auto vol_dst = vol_col.asFloat32();
  const auto vm_dst = vm_col.asFloat32();
  const auto d2_dst = d2_col.asFloat32();
  const auto disp_dst = disp_col.asFloat32();

  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    for (std::size_t comp = 0U; comp < 6U; ++comp) {
      tensor_dst[(idx * 6U) + comp] = result.strain_tensors[idx].at(comp);
    }
    vol_dst[idx] = result.volumetric_strain[idx];
    vm_dst[idx] = result.von_mises_strain[idx];
    d2_dst[idx] = result.d2_min[idx];
    disp_dst[idx * 3U] = result.displacements[idx][0];
    disp_dst[(idx * 3U) + 1U] = result.displacements[idx][1];
    disp_dst[(idx * 3U) + 2U] = result.displacements[idx][2];
  }
  return result;
}

analysis::Histogram AtomicStrainCalculator::calculate(const core::Cell &reference_cell,
                                                      const core::Cell &current_cell,
                                                      AtomicStrainParams params) {
  const auto result = calculatePerAtom(reference_cell, current_cell, params);
  const std::size_t num_bins = std::max<std::size_t>(params.num_bins, 1U);
  const double max_vm = std::max(static_cast<double>(params.max_von_mises), 1e-6);
  const double bin_width = max_vm / static_cast<double>(num_bins);

  analysis::Histogram hist;
  hist.title = "Atomic von Mises Shear Strain";
  hist.x_label = "von Mises Shear Strain";
  hist.x_unit = "";
  hist.y_label = "Count";
  hist.y_unit = "atoms";
  hist.bins.resize(num_bins);
  std::vector<real_t> counts(num_bins, static_cast<real_t>(0.0));
  for (std::size_t bin = 0U; bin < num_bins; ++bin) {
    hist.bins[bin] = static_cast<real_t>((static_cast<double>(bin) + 0.5) * bin_width);
  }
  for (std::size_t idx = 0U; idx < result.von_mises_strain.size(); ++idx) {
    if (result.valid[idx] == 0U) {
      continue;
    }
    const auto bin = static_cast<std::size_t>(
        std::clamp(std::floor(static_cast<double>(result.von_mises_strain[idx]) / bin_width), 0.0,
                   static_cast<double>(num_bins - 1U)));
    counts[bin] += static_cast<real_t>(1.0);
  }
  hist.partials["Total"] = std::move(counts);
  return hist;
}

} // namespace correlation::calculators
