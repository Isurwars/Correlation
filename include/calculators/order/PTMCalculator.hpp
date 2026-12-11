/**
 * @file PTMCalculator.hpp
 * @brief Polyhedral Template Matching (PTM) local crystal classifier, orientation quaternion
 * solver, and Inverse Pole Figure (IPF) coloring (Larsen et al., MSMSE 2016).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace correlation::calculators {

/**
 * @enum PTMStructureType
 * @brief Crystal structure classes identified by Polyhedral Template Matching.
 */
enum class PTMStructureType : std::uint8_t {
  Other = 0,
  FCC = 1,
  HCP = 2,
  BCC = 3,
  ICO = 4,
  SC = 5,
  CubicDiamond = 6,
  HexDiamond = 7,
};

/**
 * @struct PTMParams
 * @brief Configuration options for Polyhedral Template Matching.
 */
struct PTMParams {
  float rmsd_cutoff{0.12F}; ///< Maximum allowed scale-invariant RMSD for a valid template match.
  bool enable_fcc{true};
  bool enable_hcp{true};
  bool enable_bcc{true};
  bool enable_ico{true};
  bool enable_sc{true};
  bool enable_cubic_diamond{true};
  bool enable_hex_diamond{true};
  std::array<float, 3> ipf_axis{0.0F, 0.0F, 1.0F}; ///< Reference sample axis for IPF RGB coloring.
};

/**
 * @struct PTMResult
 * @brief Per-atom PTM structure types, RMSD values, orientation quaternions, local scales, and IPF
 * colors.
 */
struct PTMResult {
  std::vector<PTMStructureType> structure_types;     ///< Classified crystal structure per atom.
  std::vector<float> rmsd;                           ///< Best-fit scale-invariant RMSD per atom.
  std::vector<std::array<float, 4>> orientations;    ///< Unit quaternion (w, x, y, z) per atom.
  std::vector<float> scales;                         ///< Optimal local scale factor per atom.
  std::vector<std::array<float, 3>> ipf_colors;      ///< Normalized RGB [0, 1] IPF color per atom.
};

/**
 * @class PTMCalculator
 * @brief Identifies crystal structures and local crystallographic orientations via Polyhedral
 * Template Matching (Larsen, Schmidt & Schiotz, Modelling Simul. Mater. Sci. Eng. 24, 055007,
 * 2016).
 */
class PTMCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "PTM"; }
  [[nodiscard]] std::string_view getShortName() const override { return "ptm"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Polyhedral Template Matching (PTM) crystal classification and orientation quaternions.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Executes PTM across all atoms in the cell.
   * @param[in] cell Periodic simulation cell.
   * @param[in] params Template toggles, RMSD cutoff, and IPF reference axis.
   * @return PTMResult containing types, RMSD, orientations, scales, and IPF colors.
   */
  [[nodiscard]] static PTMResult calculatePerAtom(const correlation::core::Cell &cell,
                                                  PTMParams params = {});

  /**
   * @brief Computes PTM and writes "ptm.structure_type" (UInt8), "ptm.rmsd" (Float32),
   * "ptm.orientation" (Quat4f), "ptm.scale" (Float32), and "ptm.ipf_color" (Vec3f) into
   * cell.properties().
   */
  static PTMResult writeToPropertyTable(correlation::core::Cell &cell, PTMParams params = {});

  /**
   * @brief Computes an Inverse Pole Figure (IPF) RGB color in [0, 1]^3 for a unit quaternion and
   * reference sample axis.
   */
  [[nodiscard]] static std::array<float, 3>
  computeIpfColor(const std::array<float, 4> &quat_wxyz,
                  const std::array<float, 3> &sample_axis = {0.0F, 0.0F, 1.0F}) noexcept;

  /**
   * @brief Computes an 8-bin categorical histogram of PTM structure type counts.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell, PTMParams params = {});
};

} // namespace correlation::calculators
