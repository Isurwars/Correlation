/**
 * @file DiamondIDCalculator.hpp
 * @brief Identify Diamond Structure (cubic vs hexagonal diamond) calculator (Maras et al., CPC
 * 2016).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"

#include <cstdint>
#include <vector>

namespace correlation::calculators {

/**
 * @enum DiamondStructureType
 * @brief Diamond structure classes defined by Maras et al. (Comput. Phys. Commun. 205, 13, 2016).
 */
enum class DiamondStructureType : std::uint8_t {
  Other = 0,
  CubicDiamond = 1,
  CubicDiamondFirstNeighbor = 2,
  CubicDiamondSecondNeighbor = 3,
  HexDiamond = 4,
  HexDiamondFirstNeighbor = 5,
  HexDiamondSecondNeighbor = 6,
};

/**
 * @class DiamondIDCalculator
 * @brief Classifies cubic diamond (Si/Ge/C) and hexagonal diamond (lonsdaleite / ice Ih) atoms
 * via 2nd-neighbor 12-atom Adaptive CNA.
 *
 * Citation: E. Maras, O. Trushin, A. Stukowski, T. Ala-Nissila, and H. Jonsson,
 * Comput. Phys. Commun. 205, 13-21 (2016).
 */
class DiamondIDCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "DiamondID"; }
  [[nodiscard]] std::string_view getShortName() const override { return "diamond"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Identifies cubic and hexagonal diamond (lonsdaleite / ice Ih) networks via "
           "2nd-neighbor CNA.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Classifies each atom into a DiamondStructureType.
   * @param[in] cell Periodic simulation cell.
   * @return Vector of DiamondStructureType labels per atom.
   */
  [[nodiscard]] static std::vector<DiamondStructureType>
  calculatePerAtom(const correlation::core::Cell &cell);

  /**
   * @brief Classifies atoms and stores UInt8 column "diamond.structure_type" in cell.properties().
   * @param[in,out] cell Periodic simulation cell.
   */
  static void writeToPropertyTable(correlation::core::Cell &cell);

  /**
   * @brief Computes a 7-bin categorical histogram of diamond structure counts.
   * @param[in] cell Periodic simulation cell.
   * @return Histogram with bins [0..6] matching DiamondStructureType values.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell);
};

} // namespace correlation::calculators
