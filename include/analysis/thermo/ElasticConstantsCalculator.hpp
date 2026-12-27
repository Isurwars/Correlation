/**
 * @file ElasticConstantsCalculator.hpp
 * @brief Elastic stiffness tensor C_ij fitting from stress-strain series,
 *        Voigt-Reuss-Hill polycrystalline moduli, and Born stability check.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <array>
#include <expected>
#include <span>
#include <string>

namespace correlation::analysis::thermo {

/**
 * @brief Single strain-stress observation in 6-component Voigt notation:
 *        [xx, yy, zz, yz, xz, xy] (engineering shear strain gamma = 2 * eps).
 */
struct StressStrainSample {
  std::array<double, 6> strain_voigt{};     ///< Dimensionless Voigt engineering strain.
  std::array<double, 6> stress_voigt_gpa{}; ///< Cauchy stress in GPa.
};

/**
 * @brief Fitted 6x6 elastic stiffness tensor and derived polycrystalline moduli (GPa).
 */
struct ElasticConstantsResult {
  std::array<std::array<double, 6>, 6> stiffness_gpa{};  ///< Symmetric C_ij (GPa).
  std::array<std::array<double, 6>, 6> compliance_inv_gpa{}; ///< Inverse S_ij = C^-1 (1/GPa).
  double bulk_voigt_gpa{0.0};    ///< Voigt upper-bound bulk modulus K_V (GPa).
  double bulk_reuss_gpa{0.0};    ///< Reuss lower-bound bulk modulus K_R (GPa).
  double bulk_hill_gpa{0.0};     ///< Hill average bulk modulus K_H (GPa).
  double shear_voigt_gpa{0.0};   ///< Voigt upper-bound shear modulus G_V (GPa).
  double shear_reuss_gpa{0.0};   ///< Reuss lower-bound shear modulus G_R (GPa).
  double shear_hill_gpa{0.0};    ///< Hill average shear modulus G_H (GPa).
  double young_hill_gpa{0.0};    ///< Isotropic Hill Young's modulus E (GPa).
  double poisson_ratio{0.0};     ///< Isotropic Hill Poisson's ratio nu.
  bool born_stable{false};       ///< True iff C_ij is strictly positive definite.
};

/**
 * @brief Stateless calculator for fitting elastic constants and polycrystalline moduli.
 */
class ElasticConstantsCalculator {
public:
  /**
   * @brief Fits the symmetric 6x6 stiffness tensor C_ij from >= 6 linearly independent
   *        stress-strain samples via ordinary least squares.
   * @param[in] samples Strain-stress observations in Voigt notation.
   * @return ElasticConstantsResult or an error string if underdetermined/singular.
   */
  [[nodiscard]] static std::expected<ElasticConstantsResult, std::string>
  fitFromStressStrain(std::span<const StressStrainSample> samples);

  /**
   * @brief Computes compliance S = C^-1, Voigt-Reuss-Hill moduli, and Born stability
   *        directly from a known 6x6 stiffness matrix C_ij (GPa).
   * @param[in] stiffness_gpa 6x6 stiffness matrix (will be symmetrized).
   * @return ElasticConstantsResult or an error string if C_ij is singular.
   */
  [[nodiscard]] static std::expected<ElasticConstantsResult, std::string>
  analyzeStiffness(const std::array<std::array<double, 6>, 6> &stiffness_gpa);
};

} // namespace correlation::analysis::thermo
