/**
 * @file PotcarAssembler.hpp
 * @brief Local-only VASP POTCAR assembler reading licensed PAW directories from VASP_PP_PATH.
 *        Never bundles or redistributes proprietary VASP pseudopotential files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstdint>
#include <expected>
#include <filesystem>
#include <span>
#include <string>
#include <vector>

namespace correlation::decks {

/**
 * @brief PAW pseudopotential selection profile for local POTCAR assembly.
 */
enum class PotcarProfile : std::uint8_t {
  Standard,    ///< Plain element directories (e.g. Si, O, Fe).
  Recommended, ///< VASP-recommended semi-core variants (_pv, _sv, _d) with fallback to Standard.
  GW,          ///< GW-ready variants (_GW) with fallback to Recommended/Standard.
};

/**
 * @brief Result summary of a local POTCAR assembly operation.
 */
struct PotcarAssemblyResult {
  std::string potcar_content;           ///< Concatenated POTCAR text.
  std::vector<std::string> resolved_dirs; ///< Exact PAW subdirectories used per species.
  double max_enmax_ev{0.0};             ///< Maximum ENMAX (eV) across all assembled species.
};

/**
 * @class PotcarAssembler
 * @brief Concatenates licensed local VASP POTCAR files in POSCAR species order.
 */
class PotcarAssembler {
public:
  /**
   * @brief Assembles POTCAR content for `species` from `pp_root` (or `VASP_PP_PATH` if empty).
   * @param[in] species Ordered unique element symbols matching POSCAR.
   * @param[in] pp_root Local directory containing PAW subdirectories (e.g. potpaw_PBE).
   * @param[in] profile Variant selection profile (Standard, Recommended, GW).
   * @return PotcarAssemblyResult with concatenated text and max ENMAX, or error string.
   */
  [[nodiscard]] static std::expected<PotcarAssemblyResult, std::string>
  assemble(std::span<const std::string> species, const std::filesystem::path &pp_root = {},
           PotcarProfile profile = PotcarProfile::Recommended);

  /**
   * @brief Assembles and writes POTCAR directly to `output_potcar`.
   */
  [[nodiscard]] static std::expected<PotcarAssemblyResult, std::string>
  assembleToFile(std::span<const std::string> species, const std::filesystem::path &output_potcar,
                 const std::filesystem::path &pp_root = {},
                 PotcarProfile profile = PotcarProfile::Recommended);
};

} // namespace correlation::decks
