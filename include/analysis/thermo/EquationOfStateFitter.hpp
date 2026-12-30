/**
 * @file EquationOfStateFitter.hpp
 * @brief Nonlinear equation-of-state (Birch-Murnaghan, Vinet, Murnaghan) fitter for E(V) data.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::analysis::thermo {

/**
 * @brief Supported isothermal equation-of-state models.
 */
enum class EosModel : uint8_t {
  BirchMurnaghan3, ///< 3rd-order Birch-Murnaghan EOS.
  Vinet,           ///< Vinet universal EOS.
  Murnaghan,       ///< Murnaghan EOS.
};

/**
 * @brief Single volume-energy data point.
 */
struct VolumeEnergyPoint {
  double volume_a3{0.0};
  double energy_ev{0.0};
};

/**
 * @brief Fitted equation-of-state parameters and goodness-of-fit diagnostics.
 */
struct EosFitResult {
  EosModel model{EosModel::BirchMurnaghan3};
  double e0_ev{0.0};           ///< Equilibrium energy E0 (eV).
  double v0_a3{0.0};           ///< Equilibrium volume V0 (A^3).
  double b0_gpa{0.0};          ///< Bulk modulus B0 (GPa).
  double b0_prime{4.0};        ///< Pressure derivative B0' (dimensionless).
  double e0_stderr_ev{0.0};    ///< Standard error on E0 (eV).
  double v0_stderr_a3{0.0};    ///< Standard error on V0 (A^3).
  double b0_stderr_gpa{0.0};   ///< Standard error on B0 (GPa).
  double b0p_stderr{0.0};      ///< Standard error on B0'.
  double residual_rms_ev{0.0}; ///< Root-mean-square energy residual (eV).
  bool ill_conditioned{
      false};        ///< True if Hessian condition estimate indicates weak B0' constraint.
  int iterations{0}; ///< Levenberg-Marquardt iterations taken.

  /**
   * @brief Evaluates the fitted EOS energy E(V) in eV at volume `volume_a3`.
   */
  [[nodiscard]] double evaluate(double volume_a3) const noexcept;
};

/**
 * @brief Stateless nonlinear Levenberg-Marquardt fitter for E(V) curves.
 */
class EquationOfStateFitter {
public:
  /**
   * @brief Fits `points` (minimum 5 distinct volumes) to the requested EOS model.
   */
  [[nodiscard]] static std::expected<EosFitResult, std::string>
  fit(std::span<const VolumeEnergyPoint> points, EosModel model = EosModel::BirchMurnaghan3);

  /**
   * @brief Evaluates an EOS model at `volume_a3` given (e0, v0, b0_gpa, b0_prime).
   */
  [[nodiscard]] static double evaluateModel(EosModel model, double volume_a3, double e0_ev,
                                            double v0_a3, double b0_gpa, double b0_prime) noexcept;
};

} // namespace correlation::analysis::thermo
