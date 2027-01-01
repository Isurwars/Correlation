/**
 * @file DmolDeckGenerator.hpp
 * @brief DMol3 input deck generator (.input, .car, .kpoints) driven by DftTaskSpec.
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
 * @brief Pure generator producing DMol3 `.input`, `.car`, and optional `.kpoints` decks.
 */
class DmolDeckGenerator {
public:
  /**
   * @brief Generates a complete DMol3 input deck for `cell` and `spec`.
   * @param[in] cell Atomic structure cell.
   * @param[in] spec Layered DFT task specification.
   * @return InputDeck mapping relative filenames to generated text, or error string.
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  generate(const core::Cell &cell, const DftTaskSpec &spec = {});
};

} // namespace correlation::decks
