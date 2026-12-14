/**
 * @file FrozenPhononCalculator.hpp
 * @brief Finite-displacement frozen-phonon harmonic lattice dynamics calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"
#include "math/LinearAlgebra.hpp"
#include "mlip/MLIPInterface.hpp"

#include <array>
#include <atomic>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace correlation::calculators {

/**
 * @enum FiniteDifferenceScheme
 * @brief Numerical differentiation scheme used to assemble force constants from atomic forces.
 */
enum class FiniteDifferenceScheme : std::uint8_t {
  Central, ///< Central differences (±δ): O(δ²) accuracy, 6*N_prim force evaluations.
  Forward  ///< Forward differences (+δ): O(δ) accuracy, 3*N_prim + 1 force evaluations.
};

/**
 * @struct QPointPathSegment
 * @brief Linear segment in fractional reciprocal coordinates for phonon band dispersion.
 */
struct QPointPathSegment {
  correlation::math::Vector3<double> start{0.0, 0.0, 0.0}; ///< Start q-point (fractional).
  correlation::math::Vector3<double> end{0.5, 0.0, 0.0};   ///< End q-point (fractional).
  std::string start_label{"G"};                            ///< High-symmetry start label.
  std::string end_label{"X"};                              ///< High-symmetry end label.
  size_t num_points{21};                                   ///< Sample count along segment (>= 2).
};

/**
 * @struct FrozenPhononParams
 * @brief Configuration parameters for frozen-phonon harmonic lattice dynamics calculations.
 */
struct FrozenPhononParams {
  const correlation::mlip::MLIPInterface *model{nullptr}; ///< MLIP force evaluator (optional).
  real_t displacement_step{static_cast<real_t>(0.01)};    ///< Finite displacement δ in Angstroms.
  FiniteDifferenceScheme diff_scheme{FiniteDifferenceScheme::Central}; ///< Differentiation scheme.
  std::array<int, 3> supercell_dims{1, 1, 1}; ///< Supercell replication (n_a, n_b, n_c).
  std::array<int, 3> q_mesh{1, 1, 1};         ///< Monkhorst-Pack q-grid for DOS & thermodynamics.
  std::vector<QPointPathSegment> band_path;   ///< Optional reciprocal-space dispersion path.
  real_t dos_sigma_mev{static_cast<real_t>(0.5)}; ///< Gaussian DOS broadening (meV).
  size_t dos_num_bins{400};                       ///< Number of Phonon DOS energy bins.
  real_t dos_e_min_mev{static_cast<real_t>(0.0)}; ///< Lower DOS energy bound (meV).
  real_t dos_e_max_mev{static_cast<real_t>(0.0)}; ///< Upper DOS bound (<=0: auto-fit).
  bool enforce_asr{true};                         ///< Enforce translational acoustic sum.
  bool symmetrize_fc{true};                       ///< Symmetrize force constants.
  bool compute_eigenvectors{true};                ///< Compute eigenvectors & PR / PDOS.
  std::vector<real_t> temperatures_k{static_cast<real_t>(300.0)}; ///< Temperatures (K) for thermo.
  real_t frequency_cutoff_thz{static_cast<real_t>(1e-2)}; ///< Lower cutoff (THz) for thermo sums.
  bool compute_eliashberg{true}; ///< Compute joint α²F(ω) & T_c when MLIP provides LDOS.
  real_t mu_star{static_cast<real_t>(0.10)}; ///< Coulomb pseudopotential μ* for Allen-Dynes T_c.
  real_t electronic_temp_k{static_cast<real_t>(300.0)}; ///< Electronic temp (K) for N_i(E_F).
  real_t omega_min_mev{static_cast<real_t>(0.5)};       ///< Low-frequency cutoff (meV) for α²F(ω).
};

/**
 * @struct SupercellMapping
 * @brief Replicated supercell and its primitive-cell atom/translation index maps.
 */
struct SupercellMapping {
  correlation::core::Cell supercell;              ///< Replicated supercell structure.
  std::array<int, 3> dims{1, 1, 1};               ///< Replication multipliers (n_a, n_b, n_c).
  size_t num_prim_atoms{0};                       ///< Atom count in primitive cell.
  std::vector<size_t> super_to_prim_atom;         ///< Maps supercell atom index -> prim index.
  std::vector<std::array<int, 3>> super_cell_idx; ///< Lattice cell index (l_a, l_b, l_c).
};

/**
 * @struct PhononModeSet
 * @brief Eigenfrequencies, eigenvectors, and participation ratios at a single wavevector q.
 */
struct PhononModeSet {
  correlation::math::Vector3<double> q_fractional{0.0, 0.0, 0.0}; ///< Fractional wavevector q.
  std::vector<double> frequencies_thz;            ///< Frequencies in THz (imaginary as negative).
  std::vector<double> frequencies_mev;            ///< Energies ħω in meV (imaginary as negative).
  std::vector<double> participation_ratios;       ///< Mode participation ratios P_ν ∈ [1/N, 1].
  std::vector<std::complex<double>> eigenvectors; ///< Column-major (3*N_prim x 3*N_prim).
};

/**
 * @struct PhononDispersion
 * @brief Phonon band structure ω(q) sampled along a sequence of reciprocal-space path segments.
 */
struct PhononDispersion {
  std::vector<double> q_distances;                          ///< Cumulative path length (Å⁻¹).
  std::vector<correlation::math::Vector3<double>> q_points; ///< Sampled fractional q-points.
  std::vector<std::vector<double>> bands_thz;               ///< Frequencies [q_idx][branch] (THz).
  std::vector<std::vector<double>> bands_mev;               ///< Energies [q_idx][branch] (meV).
  std::vector<std::pair<size_t, std::string>> high_sym_ticks; ///< (q_idx, label) tick positions.
};

/**
 * @struct HarmonicThermodynamics
 * @brief Harmonic vibrational thermodynamic quantities at a single temperature T.
 */
struct HarmonicThermodynamics {
  double temperature_k{0.0};               ///< Temperature T (K).
  double zpe_ev_per_atom{0.0};             ///< Zero-point energy E_ZPE (eV/atom).
  double free_energy_ev_per_atom{0.0};     ///< Vibrational Helmholtz free energy F_vib (eV/atom).
  double internal_energy_ev_per_atom{0.0}; ///< Vibrational internal energy U_vib (eV/atom).
  double entropy_kb_per_atom{0.0};         ///< Vibrational entropy S_vib (k_B/atom).
  double heat_capacity_kb_per_atom{0.0};   ///< Isochoric heat capacity C_v (k_B/atom).
};

/**
 * @struct FrozenPhononResult
 * @brief Complete output bundle from a frozen-phonon harmonic lattice dynamics calculation.
 */
struct FrozenPhononResult {
  correlation::analysis::Histogram phonon_dos;     ///< Total & species-projected DOS (meV).
  correlation::analysis::Histogram eliashberg_a2f; ///< Joint α²F(ω) spectrum (empty if no LDOS).
  correlation::analysis::SuperconductingDiagnostics superconducting; ///< λ, ω_log, ω_2, T_c.
  PhononModeSet gamma_modes;                          ///< Vibrational modes at Γ = (0,0,0).
  PhononDispersion dispersion;                        ///< Band dispersion along band_path.
  std::vector<HarmonicThermodynamics> thermodynamics; ///< Thermodynamic table vs T.
  std::vector<double> force_constants;                ///< Row-major (3*N_p x 3*N_s) in eV/Å².
  std::vector<double> fermi_dos_gradients;            ///< ∂N_i(E_F)/∂r_{iα} (size 3*N_p, eV⁻¹Å⁻¹).
  std::vector<double> atom_fermi_dos;                 ///< Equilibrium N_i(E_F) (size N_p, eV⁻¹).
  size_t num_prim_atoms{0};                           ///< Number of atoms in primitive cell.
  size_t num_super_atoms{0};                          ///< Number of atoms in supercell.
  size_t imaginary_mode_count{0};                     ///< Count of modes with ω < -cutoff at Γ.
};

/**
 * @class FrozenPhononCalculator
 * @brief Computes harmonic force constants, dynamical matrices, phonon DOS, band dispersion,
 *        mode participation ratios, and harmonic thermodynamics via finite displacements.
 */
class FrozenPhononCalculator : public BaseCalculator {
public:
  FrozenPhononCalculator() = default;
  explicit FrozenPhononCalculator(const correlation::mlip::MLIPInterface *model) noexcept
      : model_(model) {}

  [[nodiscard]] std::string_view getName() const override { return "Frozen Phonon (Harmonic)"; }
  [[nodiscard]] std::string_view getShortName() const override { return "Phonon"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kDynamicsVibrations; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes harmonic phonon DOS, dispersion, mode localization, and thermodynamics via "
           "finite-displacement MLIP force constants.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Checks whether an MLIP engine is attached or default ORB-v3 weights are discoverable.
   * @return True if ready to evaluate forces.
   */
  [[nodiscard]] bool isConfigured() const override;

  /**
   * @brief Sets or updates the attached MLIP model engine.
   * @param[in] model Pointer to MLIPInterface engine.
   */
  void setModel(const correlation::mlip::MLIPInterface *model) noexcept { model_ = model; }

  /**
   * @brief Gets the attached MLIP model engine.
   * @return Pointer to MLIPInterface engine, or nullptr if unset.
   */
  [[nodiscard]] const correlation::mlip::MLIPInterface *getModel() const noexcept { return model_; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Replicates a primitive Cell into an (n_a x n_b x n_c) supercell with index mappings.
   * @param[in] prim Primitive unit cell.
   * @param[in] dims Supercell replication multipliers (each >= 1).
   * @return Populated SupercellMapping.
   * @throws std::invalid_argument if any dimension is <= 0 or prim has no atoms.
   */
  [[nodiscard]] static SupercellMapping buildSupercell(const correlation::core::Cell &prim,
                                                       std::array<int, 3> dims);

  /**
   * @brief Computes the harmonic force-constant matrix Φ (3*N_prim x 3*N_super, eV/Å²) via finite
   *        displacements of primitive-cell atoms in the supercell.
   * @param[in] mapping Supercell mapping built from primitive cell.
   * @param[in] model MLIP force evaluator.
   * @param[in] params Displacement step, differentiation scheme, and post-processing flags.
   * @param[in] cancel_flag Optional atomic cancellation flag.
   * @return Row-major force-constant matrix in eV/Å².
   */
  [[nodiscard]] static std::vector<double> computeForceConstants(
      const SupercellMapping &mapping, const correlation::mlip::MLIPInterface &model,
      const FrozenPhononParams &params = {}, const std::atomic<bool> *cancel_flag = nullptr);

  /**
   * @brief Applies symmetrization and/or translational Acoustic Sum Rule (ASR) projection to Φ.
   * @param[in,out] fc Row-major force-constant matrix of shape (3*n_prim, 3*n_super).
   * @param[in] n_prim Number of primitive-cell atoms.
   * @param[in] n_super Number of supercell atoms.
   * @param[in] symmetrize Symmetrize Φ when n_prim == n_super.
   * @param[in] enforce_asr Project out translational sum-rule violation.
   */
  static void enforceSymmetryAndASR(std::vector<double> &force_constants, size_t n_prim,
                                    size_t n_super, bool symmetrize = true,
                                    bool enforce_asr = true);

  /**
   * @brief Constructs and diagonalizes the dynamical matrix D(q) at a single fractional wavevector.
   * @param[in] prim Primitive unit cell.
   * @param[in] mapping Supercell mapping.
   * @param[in] fc Row-major force-constant matrix (3*N_prim x 3*N_super) in eV/Å².
   * @param[in] q_frac Wavevector in fractional reciprocal coordinates.
   * @param[in] compute_vectors Whether to compute eigenvectors and participation ratios.
   * @return PhononModeSet with frequencies (THz & meV), PR, and optional eigenvectors.
   */
  [[nodiscard]] static PhononModeSet solveAtQPoint(const correlation::core::Cell &prim,
                                                   const SupercellMapping &mapping,
                                                   std::span<const double> force_constants,
                                                   const correlation::math::Vector3<double> &q_frac,
                                                   bool compute_vectors = true);

  /**
   * @brief Computes harmonic thermodynamic quantities (ZPE, F_vib, U_vib, S_vib, C_v) vs T.
   * @param[in] q_modes Mode sets sampled across a uniform q-mesh (or single Γ mode set).
   * @param[in] n_prim Number of atoms in the primitive cell.
   * @param[in] temperatures_k Temperatures in Kelvin.
   * @param[in] freq_cutoff_thz Lower frequency threshold (THz) to exclude zero/imaginary modes.
   * @return Thermodynamic entries matching temperatures_k.
   */
  [[nodiscard]] static std::vector<HarmonicThermodynamics>
  computeThermodynamics(std::span<const PhononModeSet> q_modes, size_t n_prim,
                        std::span<const real_t> temperatures_k,
                        real_t freq_cutoff_thz = static_cast<real_t>(1e-2));

  /**
   * @brief Runs full phonon analysis (Γ modes, q-mesh DOS, dispersion, thermodynamics) from a
   *        pre-computed force-constant matrix Φ.
   * @param[in] prim Primitive unit cell.
   * @param[in] mapping Supercell mapping corresponding to Φ.
   * @param[in] fc Row-major force-constant matrix (3*N_prim x 3*N_super) in eV/Å².
   * @param[in] params Calculation parameters (q-mesh, band_path, DOS grid, temperatures).
   * @param[in] cancel_flag Optional atomic cancellation flag.
   * @return Complete FrozenPhononResult.
   */
  [[nodiscard]] static FrozenPhononResult
  calculateFromForceConstants(const correlation::core::Cell &prim, const SupercellMapping &mapping,
                              std::span<const double> force_constants,
                              const FrozenPhononParams &params = {},
                              const std::atomic<bool> *cancel_flag = nullptr);

  /**
   * @brief End-to-end frozen-phonon calculation using an MLIP force evaluator (and joint α²F(ω)
   *        when the model also returns per-atom LDOS).
   * @param[in] cell Input primitive or supercell structure.
   * @param[in] params Configuration parameters including MLIP model pointer.
   * @param[in] cancel_flag Optional atomic cancellation flag.
   * @param[in] progress_callback Optional thread-safe progress callback (0..1, status message).
   * @return Complete FrozenPhononResult.
   */
  [[nodiscard]] static FrozenPhononResult
  calculate(const correlation::core::Cell &cell, const FrozenPhononParams &params = {},
            const std::atomic<bool> *cancel_flag = nullptr,
            const std::function<void(float, const std::string &)> &progress_callback = {});

private:
  const correlation::mlip::MLIPInterface *model_{nullptr};
};

} // namespace correlation::calculators
