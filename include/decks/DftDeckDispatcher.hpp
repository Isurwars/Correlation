/**
 * @file DftDeckDispatcher.hpp
 * @brief Unified 4-code DFT input deck dispatcher translating layered DftTaskSpec
 *        into CASTEP, VASP, Quantum ESPRESSO, and DMol3 input decks.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "decks/DftTaskSpec.hpp"
#include "decks/InputDeckGenerators.hpp"

#include <expected>
#include <string>

namespace correlation::decks {

/**
 * @brief Dispatches a unified DftTaskSpec to the appropriate code-specific deck generator.
 */
class DftDeckDispatcher {
public:
  /**
   * @brief Generates a complete input deck for `spec.code` (CASTEP, VASP, QE, or DMol3).
   * @param[in] cell Atomic structure cell.
   * @param[in] spec Layered DFT task specification.
   * @return Generated InputDeck or descriptive error string.
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  generate(const core::Cell &cell, const DftTaskSpec &spec);
};

} // namespace correlation::decks
