/**
 * @file AcklandJonesCalculator.hpp
 * @brief Ackland-Jones bond-angle local crystal structure classifier (PRB 2006).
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
 * @enum AcklandJonesType
 * @brief Local crystal structure classifications defined by Ackland & Jones (PRB 73, 054104, 2006).
 */
enum class AcklandJonesType : std::uint8_t {
  Other = 0,
  FCC = 1,
  HCP = 2,
  BCC = 3,
  ICO = 4,
};

/**
 * @class AcklandJonesCalculator
 * @brief Classifies each atom into FCC, HCP, BCC, ICO, or Other using bond-angle distributions.
 *
 * Citation: G. J. Ackland and A. P. Jones, Phys. Rev. B 73, 054104 (2006).
 */
class AcklandJonesCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "AcklandJones"; }
  [[nodiscard]] std::string_view getShortName() const override { return "aj"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Classifies local crystal structure (FCC, HCP, BCC, ICO) via Ackland-Jones bond-angle "
           "analysis.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Classifies each atom in the cell into an AcklandJonesType.
   * @param[in] cell Periodic simulation cell.
   * @return Vector of AcklandJonesType labels per atom.
   */
  [[nodiscard]] static std::vector<AcklandJonesType>
  calculatePerAtom(const correlation::core::Cell &cell);

  /**
   * @brief Classifies atoms and stores UInt8 column "aj.structure_type" in cell.properties().
   * @param[in,out] cell Periodic simulation cell.
   */
  static void writeToPropertyTable(correlation::core::Cell &cell);

  /**
   * @brief Computes a 5-bin categorical histogram of structure type counts.
   * @param[in] cell Periodic simulation cell.
   * @return Histogram with bins [0..4] corresponding to Other, FCC, HCP, BCC, ICO.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell);
};

} // namespace correlation::calculators
