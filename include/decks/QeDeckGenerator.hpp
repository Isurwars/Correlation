/**
 * @file QeDeckGenerator.hpp
 * @brief Quantum ESPRESSO multi-file input deck generator (pw.x, bands.x, dos.x,
 *        projwfc.x, pp.x, ph.x, q2r.x, matdyn.x, neb.x) driven by DftTaskSpec.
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
 * @brief Pure generator producing Quantum ESPRESSO input decks from DftTaskSpec.
 */
class QeDeckGenerator {
public:
  /**
   * @brief Generates a complete Quantum ESPRESSO input deck for `cell` and `spec`.
   * @param[in] cell Atomic structure cell.
   * @param[in] spec Layered DFT task specification.
   * @return InputDeck mapping relative filenames to generated text, or error string.
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  generate(const core::Cell &cell, const DftTaskSpec &spec = {});
};

} // namespace correlation::decks
