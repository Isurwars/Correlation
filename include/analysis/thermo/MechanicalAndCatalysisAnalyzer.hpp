/**
 * @file MechanicalAndCatalysisAnalyzer.hpp
 * @brief VASPKIT-Pro parity Voigt-Reuss-Hill (VRH) elastic moduli, universal elastic anisotropy,
 *        Born mechanical stability criteria, and harmonic catalysis Gibbs free-energy corrections.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <array>
#include <cstddef>
#include <expected>
#include <span>
#include <string>

namespace correlation::analysis::thermo {

/**
 * @brief Polycrystalline Voigt-Reuss-Hill mechanical properties and Born stability diagnostics.
 */
struct ElasticPropertiesResult {
  double bulk_voigt_gpa{0.0};
  double bulk_reuss_gpa{0.0};
  double bulk_hill_gpa{0.0};
  double shear_voigt_gpa{0.0};
  double shear_reuss_gpa{0.0};
  double shear_hill_gpa{0.0};
  double young_modulus_gpa{0.0};
  double poisson_ratio{0.0};
  double pugh_ratio{0.0};           ///< B_H / G_H (> 1.75 indicates ductility).
  double universal_anisotropy{0.0}; ///< A^U = 5*(G_V/G_R) + (B_V/B_R) - 6 (>= 0; 0 = isotropic).
  double min_eigenvalue_gpa{0.0};   ///< Minimum eigenvalue of symmetrized 6x6 stiffness matrix.
  bool born_stable{false};          ///< True iff all 6 stiffness eigenvalues are strictly > 0.
};

/**
 * @brief Harmonic adsorbate / catalysis Gibbs free-energy correction at temperature T.
 */
struct CatalysisThermoResult {
  double temperature_k{298.15};
  double zpe_ev{0.0};             ///< Zero-point energy sum(0.5 * h * nu_i) (eV).
  double thermal_enthalpy_ev{0.0}; ///< Integrated vibrational enthalpy int_0^T Cv dT (eV).
  double entropy_ts_ev{0.0};      ///< Vibrational T * S_vib (eV).
  double gibbs_correction_ev{0.0}; ///< ZPE + H_vib - T * S_vib (eV).
  size_t active_modes{0U};        ///< Number of real positive modes included.
};

/**
 * @class MechanicalAndCatalysisAnalyzer
 * @brief Stateless analyzer for 6x6 stiffness tensors (VRH/Born) and catalysis thermal corrections.
 */
class MechanicalAndCatalysisAnalyzer {
public:
  /**
   * @brief Computes Voigt-Reuss-Hill moduli, universal anisotropy, and Born stability from a
   *        6x6 Voigt elastic stiffness tensor C_ij (in GPa).
   * @param[in] stiffness_gpa Symmetric 6x6 elastic stiffness matrix in GPa.
   * @return ElasticPropertiesResult on success, or an error string if entries are non-finite.
   */
  [[nodiscard]] static std::expected<ElasticPropertiesResult, std::string>
  analyzeElasticTensor(const std::array<std::array<double, 6>, 6> &stiffness_gpa);

  /**
   * @brief Computes harmonic adsorbate Gibbs free-energy corrections from vibrational frequencies
   *        (in cm^-1) at `temperature_k` (ignoring imaginary modes <= freq_cutoff_cm1).
   * @param[in] frequencies_cm1 Harmonic vibrational frequencies in cm^-1.
   * @param[in] temperature_k Thermodynamic temperature in Kelvin (> 0).
   * @param[in] freq_cutoff_cm1 Lower frequency cutoff in cm^-1 (clamped >= 0).
   * @return CatalysisThermoResult on success, or an error string on invalid temperature.
   */
  [[nodiscard]] static std::expected<CatalysisThermoResult, std::string>
  computeAdsorbateThermo(std::span<const double> frequencies_cm1, double temperature_k = 298.15,
                         double freq_cutoff_cm1 = 10.0);
};

} // namespace correlation::analysis::thermo
