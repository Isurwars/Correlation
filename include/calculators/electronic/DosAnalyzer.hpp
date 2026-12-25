/**
 * @file DosAnalyzer.hpp
 * @brief Total and orbital/element-projected electronic density of states (DOS/PDOS)
 *        broadening, integration, and d-band center analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "results/CalculationResult.hpp"

#include <cstdint>
#include <expected>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace correlation::calculators::electronic {

/**
 * @brief Spectral smearing kernel for electronic DOS broadening.
 */
enum class BroadeningKind : uint8_t {
  Gaussian,
  Lorentzian,
};

/**
 * @brief Parameters controlling DOS/PDOS grid construction and broadening.
 */
struct DosSettings {
  double energy_min_ev{-15.0};
  double energy_max_ev{10.0};
  double energy_step_ev{0.02};
  /// Gaussian sigma or Lorentzian half-width at half-maximum (HWHM) in eV.
  double sigma_ev{0.10};
  BroadeningKind kernel{BroadeningKind::Gaussian};
  /// When true, shifts energies by -fermi_energy_ev so E_F = 0.
  bool align_fermi{true};
};

/**
 * @brief Broadened total DOS, spin channels, integrated DOS, and projected PDOS curves.
 */
struct DosResult {
  std::vector<double> energies_ev;
  std::vector<double> total_dos;
  std::vector<double> spin_up_dos;
  std::vector<double> spin_down_dos;
  std::vector<double> integrated_dos;
  std::map<std::string, std::vector<double>> element_pdos;
  std::map<std::string, std::vector<double>> orbital_pdos;
  std::map<std::string, std::vector<double>> element_orbital_pdos;
  double fermi_energy_ev{0.0};
};

/**
 * @brief Computes broadened electronic TDOS, PDOS, integrated DOS, and band-center moments.
 */
class DosAnalyzer {
public:
  /**
   * @brief Computes total DOS and optional projected PDOS curves from ElectronicBands.
   * @param[in] bands Parsed electronic eigenvalues and k-point weights.
   * @param[in] settings Energy window, grid spacing, and broadening parameters.
   * @param[in] pdos Optional orbital projector weights for element/orbital PDOS decomposition.
   * @param[in] cell Optional structure cell mapping atom indices to element symbols.
   * @return Populated DosResult on success, or an error string on invalid inputs.
   */
  [[nodiscard]] static std::expected<DosResult, std::string>
  calculate(const results::ElectronicBands &bands, const DosSettings &settings = {},
            const results::PdosWeights *pdos = nullptr, const core::Cell *cell = nullptr);

  /**
   * @brief Computes the first moment (band center) of a DOS curve within [e_min, e_max].
   *        Formula: integral(E * rho(E) dE) / integral(rho(E) dE).
   * @return Band center in eV, or std::nullopt if the integrated weight is zero.
   */
  [[nodiscard]] static std::optional<double>
  bandCenter(const std::vector<double> &energies_ev, const std::vector<double> &dos_values,
             double e_min = -1e9, double e_max = 1e9);
};

} // namespace correlation::calculators::electronic
