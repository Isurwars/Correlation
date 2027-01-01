/**
 * @file PpMetadataRegistry.hpp
 * @brief Lightweight pseudopotential and basis-set metadata registry for QE (SSSP),
 *        VASP (recommended PAW), CASTEP (OTFG), and DMol3 (basis/core) with local
 *        user-path resolution and zero bundled binary pseudopotentials.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::decks {

/**
 * @brief Quantum ESPRESSO SSSP metadata profile.
 */
enum class QePseudoProfile : std::uint8_t {
  SsspEfficiency, ///< SSSP v1.3 Efficiency (lower cutoffs, faster).
  SsspPrecision,  ///< SSSP v1.3 Precision (higher cutoffs, tighter accuracy).
};

/**
 * @brief Pseudopotential metadata entry for a single element in Quantum ESPRESSO.
 */
struct QePseudoEntry {
  std::string symbol;
  std::string filename;
  double ecutwfc_ry{60.0};
  double ecutrho_ry{480.0};
  bool is_fallback{false};
};

/**
 * @brief Aggregated Quantum ESPRESSO cutoff recommendation for a Cell.
 */
struct QeCutoffRecommendation {
  double ecutwfc_ry{60.0};
  double ecutrho_ry{480.0};
  std::vector<QePseudoEntry> species_entries;
};

/**
 * @brief Result of verifying local pseudopotential files on disk.
 */
struct PseudoPathCheck {
  std::filesystem::path resolved_dir;
  std::vector<std::string> found_files;
  std::vector<std::string> missing_files;

  /**
   * @brief Returns true when every required pseudopotential file exists locally.
   */
  [[nodiscard]] bool allFound() const noexcept { return missing_files.empty(); }
};

/**
 * @brief Lightweight metadata registry for DFT pseudopotentials and localized basis sets.
 */
class PpMetadataRegistry {
public:
  /**
   * @brief Looks up recommended QE UPF filename and cutoffs (Ry) for an element.
   * @param[in] symbol Chemical element symbol (e.g. "Si", "O", "Fe").
   * @param[in] profile SSSP Efficiency or Precision profile.
   * @return Metadata entry (returns safe fallback entry if species is unlisted).
   */
  [[nodiscard]] static QePseudoEntry
  lookupQePseudo(std::string_view symbol,
                 QePseudoProfile profile = QePseudoProfile::SsspEfficiency);

  /**
   * @brief Computes cell-wide recommended QE `ecutwfc` and `ecutrho` (in Ry).
   * @param[in] cell Atomic structure cell.
   * @param[in] profile SSSP Efficiency or Precision profile.
   * @return Aggregated maximum cutoffs and per-species UPF metadata.
   */
  [[nodiscard]] static QeCutoffRecommendation
  recommendQeCutoffs(const core::Cell &cell,
                     QePseudoProfile profile = QePseudoProfile::SsspEfficiency);

  /**
   * @brief Verifies whether the recommended QE UPF files exist in `pseudo_dir`.
   * @param[in] cell Atomic structure cell.
   * @param[in] pseudo_dir Explicit directory, or empty to consult `ESPRESSO_PSEUDO`.
   * @param[in] profile SSSP profile used for filenames.
   * @return Path check summary listing found and missing UPF files.
   */
  [[nodiscard]] static PseudoPathCheck
  checkQePseudoFiles(const core::Cell &cell, const std::filesystem::path &pseudo_dir = {},
                     QePseudoProfile profile = QePseudoProfile::SsspEfficiency);

  /**
   * @brief Returns the recommended VASP PAW directory variant (e.g. "Li_sv", "Fe_pv", "Si").
   * @param[in] symbol Chemical element symbol.
   * @return Recommended PAW subdirectory name.
   */
  [[nodiscard]] static std::string recommendedVaspVariant(std::string_view symbol);

  /**
   * @brief Validates a DMol3 basis set token (min, dn, dnd, dnp, tnp).
   * @param[in] basis Basis set string.
   * @return True if supported by DMol3.
   */
  [[nodiscard]] static bool isValidDmolBasis(std::string_view basis) noexcept;

  /**
   * @brief Validates a DMol3 core treatment token (all, ecp, dspp, vpsr).
   * @param[in] core Core treatment string.
   * @return True if supported by DMol3.
   */
  [[nodiscard]] static bool isValidDmolCoreTreatment(std::string_view core) noexcept;

  /**
   * @brief Recommends DMol3 core treatment ("dspp" for heavy Z >= 37 elements, else "all").
   * @param[in] cell Atomic structure cell.
   * @return Recommended DMol3 core treatment identifier.
   */
  [[nodiscard]] static std::string_view recommendDmolCoreTreatment(const core::Cell &cell);

  /**
   * @brief Resolves a local PP directory from an explicit override or environment variable.
   * @param[in] explicit_dir User-specified directory (takes precedence if non-empty).
   * @param[in] env_var Environment variable name (e.g. "ESPRESSO_PSEUDO", "VASP_PP_PATH").
   * @return Resolved directory path if available.
   */
  [[nodiscard]] static std::optional<std::filesystem::path>
  resolveLocalDir(const std::filesystem::path &explicit_dir, std::string_view env_var);
};

} // namespace correlation::decks
