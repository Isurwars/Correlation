/**
 * @file CalculationResult.hpp
 * @brief Unified container for DFT and classical MD calculation outputs
 *        (energies, forces, stress, electronic bands, PDOS weights, phonons,
 *        volumetric grids, thermodynamic logs, and trajectories).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Trajectory.hpp"
#include "core/VolumetricGrid.hpp"

#include <array>
#include <complex>
#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results {

/**
 * @brief Simulation code that produced a CalculationResult.
 */
enum class CodeOrigin : uint8_t {
  Unknown,
  CASTEP,
  VASP,
  LAMMPS,
  QuantumEspresso,
  DMol3,
  CP2K,
  MLIP,
};

/**
 * @brief Single electronic self-consistent-field (SCF) convergence step.
 */
struct ScfStep {
  int iteration{0};
  double energy_ev{0.0};
  double delta_energy_ev{0.0};
  double fermi_energy_ev{0.0};
};

/**
 * @brief Single ionic relaxation or molecular dynamics step summary.
 */
struct IonicStep {
  int step{0};
  double total_energy_ev{0.0};
  double free_energy_ev{0.0};
  double max_force_ev_a{0.0};
  double pressure_gpa{0.0};
  double temperature_k{0.0};
  double volume_a3{0.0};
  std::vector<ScfStep> scf_steps;
};

/**
 * @brief Symmetric 3x3 stress tensor in GPa.
 */
struct StressTensor {
  std::array<std::array<double, 3>, 3> gpa{};

  /**
   * @brief Hydrostatic pressure P = -Tr(sigma) / 3 in GPa.
   */
  [[nodiscard]] double pressureGPa() const noexcept;
};

/**
 * @brief Electronic Kohn-Sham eigenvalues and occupations on a k-point set or path.
 */
struct ElectronicBands {
  /// Number of spin channels (1 for non-spin-polarized or SOC spinors, 2 for collinear spin).
  int num_spins{1};
  bool is_spin_orbit{false};
  int num_kpoints{0};
  int num_bands{0};
  double fermi_energy_ev{0.0};
  double num_electrons{0.0};
  /// Fractional k-point coordinates.
  std::vector<std::array<double, 3>> kpoints;
  /// Integration weights summing to 1.0 (or uniform for band-structure paths).
  std::vector<double> kpoint_weights;
  /// Flat eigenvalues in eV: layout [spin * num_kpoints * num_bands + k * num_bands + band].
  std::vector<double> eigenvalues_ev;
  /// Optional flat occupations with the same layout as eigenvalues_ev.
  std::vector<double> occupations;

  /**
   * @brief Bounds-checked eigenvalue lookup in eV.
   */
  [[nodiscard]] double eigenvalue(int spin, int kpt, int band) const;

  /**
   * @brief Bounds-checked occupation lookup (returns 0.0 if occupations are not populated).
   */
  [[nodiscard]] double occupation(int spin, int kpt, int band) const;
};

/**
 * @brief Orbital-projected density-of-states (PDOS) projector weights.
 */
struct PdosWeights {
  int num_spins{1};
  int num_kpoints{0};
  int num_bands{0};
  int num_orbitals{0};
  /// Zero-based atom index for each orbital projector.
  std::vector<int> orbital_atom_index;
  /// Angular momentum quantum number l (0=s, 1=p, 2=d, 3=f) per projector.
  std::vector<int> orbital_angular_momentum;
  /// Magnetic quantum number m per projector.
  std::vector<int> orbital_magnetic_quantum;
  /// Flat weights: layout [((spin * num_kpoints + k) * num_bands + band) * num_orbitals + orb].
  std::vector<double> weights;

  /**
   * @brief Bounds-checked projector weight lookup.
   */
  [[nodiscard]] double weight(int spin, int kpt, int band, int orbital) const;
};

/**
 * @brief Single harmonic phonon eigenmode at a given q-point.
 */
struct PhononMode {
  double frequency_cm1{0.0};
  double frequency_thz{0.0};
  std::optional<double> ir_intensity;
  std::optional<double> raman_activity;
  /// Complex Cartesian displacement eigenvector per atom (size = num_atoms when populated).
  std::vector<std::array<std::complex<double>, 3>> eigenvectors;
};

/**
 * @brief Harmonic phonon dispersion, eigenvectors, and density of states.
 */
struct PhononData {
  int num_atoms{0};
  std::vector<std::array<double, 3>> qpoints;
  std::vector<double> qpoint_weights;
  std::vector<std::vector<PhononMode>> modes_by_qpoint;
  std::vector<double> dos_frequencies_cm1;
  std::vector<double> dos_values;
};

/**
 * @brief Tabular thermodynamic time series (e.g. a single LAMMPS `run` block or CASTEP `.md` log).
 */
struct ThermoSeries {
  std::vector<std::string> column_names;
  std::map<std::string, std::vector<double>> columns;

  [[nodiscard]] size_t rowCount() const noexcept;
  [[nodiscard]] bool hasColumn(std::string_view col) const;
};

/**
 * @brief Macroscopic dielectric tensors and Born effective charges (e.g. VASP LEPSILON/DFPT).
 */
struct DielectricData {
  /// High-frequency (electronic / clamped-ion) dielectric tensor.
  std::optional<std::array<std::array<double, 3>, 3>> epsilon_electronic;
  /// Ionic contribution to the static dielectric tensor.
  std::optional<std::array<std::array<double, 3>, 3>> epsilon_ionic;
  /// Total static dielectric tensor (electronic + ionic when both are available).
  std::optional<std::array<std::array<double, 3>, 3>> epsilon_static;
  /// Born effective charge tensors Z* (in |e|) per atom.
  std::vector<std::array<std::array<double, 3>, 3>> born_charges;

  /**
   * @brief Maximum absolute element of the acoustic sum-rule residual sum_i Z*_i.
   */
  [[nodiscard]] double bornAcousticSumRuleResidual() const noexcept;
};

/**
 * @brief Per-atom solid-state NMR shielding and electric field gradient (EFG) tensors.
 */
struct NmrAtomData {
  std::string species;
  int atom_index{0};
  std::optional<std::array<std::array<double, 3>, 3>> shielding_tensor;
  std::optional<double> shielding_iso;
  std::optional<double> shielding_aniso;
  std::optional<double> shielding_asym;
  std::optional<std::array<std::array<double, 3>, 3>> efg_tensor;
  std::optional<double> efg_vzz;
  std::optional<double> efg_asym;
  std::optional<double> quadrupole_cq_mhz;
};

/**
 * @brief Solid-state NMR parameters parsed from e.g. CASTEP `.magres`.
 */
struct NmrData {
  std::string shielding_units{"ppm"};
  std::string efg_units{"au"};
  std::vector<NmrAtomData> atoms;
};

/**
 * @brief Electronic density of states (total, integrated, and optional site/orbital-projected).
 */
struct DosData {
  int num_spins{1};
  double fermi_energy_ev{0.0};
  std::vector<double> energies_ev;
  /// Total DOS per spin channel: shape [num_spins][nedos].
  std::vector<std::vector<double>> total_dos;
  /// Integrated DOS per spin channel: shape [num_spins][nedos].
  std::vector<std::vector<double>> integrated_dos;
  int num_ions{0};
  std::vector<std::string> orbital_labels;
  /// Dense float32 partial DOS: layout [((ion * num_spins + spin) * num_orbitals + orb) * nedos +
  /// e].
  std::vector<float> partial_dos;

  /**
   * @brief Bounds-checked partial DOS lookup.
   */
  [[nodiscard]] float partial(int ion, int spin, int orbital, size_t energy_idx) const;
};

/**
 * @brief Parse-time selection filter to bound memory on multi-GB orbital projection files.
 */
struct ProjectionFilter {
  /// Zero-based ion indices to retain (empty retains all ions).
  std::vector<int> ions;
  /// Orbital names to retain (e.g. "s", "px", or shell "p" when sum_m=true; empty retains all).
  std::vector<std::string> orbitals;
  /// When true, sum m-resolved sub-orbitals into l-shells (s, p, d, f) during parsing.
  bool sum_m{false};
};

/**
 * @brief Compact float32 SoA store for k/band/ion/orbital wave-function projections (e.g. PROCAR).
 */
struct ProjectionStore {
  int num_spins{1};
  int num_kpoints{0};
  int num_bands{0};
  int num_ions{0};
  int num_orbitals{0};
  /// Zero-based original ion index for each stored ion slot (size = num_ions).
  std::vector<int> kept_ions;
  /// Label for each stored orbital slot (size = num_orbitals).
  std::vector<std::string> orbital_labels;
  /// Dense float32 values: layout [(((spin * num_kpoints + k) * num_bands + b) * num_ions + i) *
  /// num_orbitals + o].
  std::vector<float> data;

  /**
   * @brief Bounds-checked projection weight lookup.
   */
  [[nodiscard]] float at(int spin, int kpt, int band, int ion, int orbital) const;

  /**
   * @brief Sum of stored projection weights for a single (spin, kpt, band) state in double
   * precision.
   */
  [[nodiscard]] double stateSum(int spin, int kpt, int band) const;

  /**
   * @brief Approximate heap size of the dense projection buffer in bytes.
   */
  [[nodiscard]] size_t memoryBytes() const noexcept { return data.size() * sizeof(float); }
};

/**
 * @brief Unified container aggregating all parsed outputs of a calculation directory or file.
 */
struct CalculationResult {
  CodeOrigin origin{CodeOrigin::Unknown};
  std::string source_path;
  std::string title;
  std::string code_version;
  bool converged{false};

  std::optional<double> total_energy_ev;
  std::optional<double> free_energy_ev;
  std::optional<double> fermi_energy_ev;
  std::optional<StressTensor> stress;

  std::vector<math::Vector3<double>> forces_ev_a;
  std::vector<double> mulliken_charges;
  std::vector<double> hirshfeld_charges;
  std::vector<double> magnetic_moments;
  std::vector<IonicStep> ionic_history;

  std::optional<ElectronicBands> bands;
  std::optional<PdosWeights> pdos;
  std::optional<DosData> dos;
  std::optional<ProjectionStore> projections;
  std::optional<PhononData> phonons;
  std::optional<DielectricData> dielectric;
  std::optional<NmrData> nmr;
  std::vector<core::VolumetricGrid> grids;
  std::vector<ThermoSeries> thermo_runs;
  std::optional<core::Trajectory> trajectory;
  std::map<std::string, std::string> metadata;

  [[nodiscard]] bool hasBands() const noexcept { return bands.has_value(); }
  [[nodiscard]] bool hasPdos() const noexcept { return pdos.has_value(); }
  [[nodiscard]] bool hasDos() const noexcept { return dos.has_value(); }
  [[nodiscard]] bool hasProjections() const noexcept { return projections.has_value(); }
  [[nodiscard]] bool hasPhonons() const noexcept { return phonons.has_value(); }
  [[nodiscard]] bool hasDielectric() const noexcept { return dielectric.has_value(); }
  [[nodiscard]] bool hasNmr() const noexcept { return nmr.has_value(); }
  [[nodiscard]] bool hasGrids() const noexcept { return !grids.empty(); }
  [[nodiscard]] bool hasTrajectory() const noexcept { return trajectory.has_value(); }

  /**
   * @brief Finds the first volumetric grid matching the given name.
   * @return Pointer to matching VolumetricGrid, or nullptr if absent.
   */
  [[nodiscard]] const core::VolumetricGrid *findGrid(std::string_view grid_name) const noexcept;

  /**
   * @brief Returns the maximum Euclidean force magnitude in eV/A (0.0 if forces are empty).
   */
  [[nodiscard]] double maxForceMagnitude() const noexcept;
};

/**
 * @brief Converts a CodeOrigin enum to a human-readable string.
 */
[[nodiscard]] std::string_view toString(CodeOrigin origin) noexcept;

} // namespace correlation::results
