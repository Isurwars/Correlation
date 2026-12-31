/**
 * @file InputDeckGenerators.hpp
 * @brief Pure-function input deck generators for CASTEP (.param/.cell), LAMMPS (in.lammps/.data),
 *        and multi-directory batch workflow trees (EOS, cutoff convergence).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <cstdint>
#include <expected>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace correlation::decks {

/**
 * @brief Generated input deck mapping relative file paths to file contents.
 */
struct InputDeck {
  std::map<std::string, std::string> files;

  /**
   * @brief Writes all deck files under `root_dir`, creating parent directories as needed.
   */
  [[nodiscard]] std::expected<void, std::string>
  writeToDirectory(const std::filesystem::path &root_dir) const;
};

/**
 * @brief Supported CASTEP calculation workflow presets.
 */
enum class CastepPreset : uint8_t {
  SinglePoint,
  GeometryOptimization,
  BandStructure,
  Dos,
  Phonon,
  AIMD,
};

/**
 * @brief Configuration for generating a CASTEP `.param` + `.cell` input deck.
 */
struct CastepDeckSpec {
  std::string seed_name{"structure"};
  CastepPreset preset{CastepPreset::SinglePoint};
  std::string xc_functional{"PBE"};
  double cutoff_energy_ev{600.0};
  double kpoint_mp_spacing{0.04};
  bool spin_polarized{false};
  bool spin_orbit_coupling{false};
  bool calculate_stress{true};
  bool write_formatted_density{false};
  double md_temperature_k{300.0};
  double md_timestep_fs{1.0};
  int md_num_steps{100};
  double symprec{1e-4};
};

/**
 * @brief Pure generator producing complete CASTEP `.param` and `.cell` decks.
 */
class CastepDeckGenerator {
public:
  [[nodiscard]] static std::expected<InputDeck, std::string> generate(const core::Cell &cell,
                                                                      const CastepDeckSpec &spec = {});
};

/**
 * @brief Supported LAMMPS molecular dynamics / minimization presets.
 */
enum class LammpsPreset : uint8_t {
  Minimize,
  NVT,
  NPT,
  MeltQuench,
};

/**
 * @brief Configuration for generating a LAMMPS `in.lammps` + `structure.data` deck.
 */
struct LammpsDeckSpec {
  std::string seed_name{"structure"};
  LammpsPreset preset{LammpsPreset::NVT};
  std::string units{"metal"};
  std::string atom_style{"atomic"};
  std::string pair_style{"lj/cut 10.0"};
  std::vector<std::string> pair_coeffs{"* * 0.0103 3.405"};
  double timestep{0.001};
  double temperature_k{300.0};
  double melt_temperature_k{2000.0};
  double pressure_bar{0.0};
  int run_steps{10000};
  int thermo_every{100};
  int dump_every{500};
  uint64_t velocity_seed{4928459};
};

/**
 * @brief Pure generator producing complete LAMMPS `in.lammps` and `structure.data` decks.
 */
class LammpsDeckGenerator {
public:
  [[nodiscard]] static std::expected<InputDeck, std::string> generate(const core::Cell &cell,
                                                                      const LammpsDeckSpec &spec = {});
};

/**
 * @brief Supported VASP calculation presets.
 */
enum class VaspPreset : uint8_t {
  Static,
  Relax,
  BandStructure,
  Dos,
  Phonon,
  AIMD,
};

/**
 * @brief Specification for generating VASP `INCAR`, `KPOINTS`, `POSCAR`, and `POTCAR.spec`.
 */
struct VaspDeckSpec {
  VaspPreset preset{VaspPreset::Static};
  std::string xc_functional{"PE"}; ///< GGA functional tag (e.g. PE, PS, RP).
  double encut_ev{520.0};
  double kpoint_spacing{0.04}; ///< Approximate k-mesh spacing in 1/Angstrom.
  double ediff{1e-6};
  double ediffg{-0.02};
  int ismear{0};
  double sigma_ev{0.05};
  bool spin_polarized{false};
  bool spin_orbit_coupling{false};
  bool write_chgcar{false};
  bool write_locpot{false};
  double md_temperature_k{300.0};
  double md_timestep_fs{1.0};
  int md_num_steps{1000};
};

/**
 * @brief Pure generator producing VASP `POSCAR`, `INCAR`, `KPOINTS`, and `POTCAR.spec` manifest.
 *
 * Never redistributes proprietary VASP POTCAR files; generates a `POTCAR.spec` manifest
 * listing ordered element symbols for assembly from the user's licensed POTCAR library.
 */
class VaspDeckGenerator {
public:
  [[nodiscard]] static std::expected<InputDeck, std::string> generate(const core::Cell &cell,
                                                                      const VaspDeckSpec &spec = {});

  /**
   * @brief Generates a VASP HSE06 hybrid-functional zero-weighted KPOINTS file combining
   *        a uniform SCF mesh (weight 1) with a Setyawan-Curtarolo high-symmetry k-path (weight 0).
   */
  [[nodiscard]] static std::expected<std::string, std::string>
  generateHse06Kpoints(const core::Cell &cell, double scf_kspacing = 0.05,
                       int points_per_segment = 15);
};

/**
 * @brief Generates multi-directory batch calculation trees (EOS & cutoff convergence).
 */
class WorkflowDeckGenerator {
public:
  /**
   * @brief Generates a CASTEP equation-of-state (EOS) directory tree `eos_00/`..`eos_NN/`.
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  buildCastepEosTree(const core::Cell &cell, const CastepDeckSpec &base_spec,
                     double max_strain = 0.04, int num_points = 5);

  /**
   * @brief Generates a CASTEP plane-wave cutoff convergence tree `encut_<E>/`.
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  buildCastepCutoffTree(const core::Cell &cell, const CastepDeckSpec &base_spec,
                        const std::vector<double> &cutoffs_ev);

  /**
   * @brief Generates a VASP equation-of-state (EOS) directory tree `eos_00/`..`eos_NN/`.
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  buildVaspEosTree(const core::Cell &cell, const VaspDeckSpec &base_spec, double max_strain = 0.04,
                   int num_points = 5);

  /**
   * @brief Generates a VASP plane-wave cutoff convergence tree `encut_<E>/`.
   */
  [[nodiscard]] static std::expected<InputDeck, std::string>
  buildVaspCutoffTree(const core::Cell &cell, const VaspDeckSpec &base_spec,
                      const std::vector<double> &cutoffs_ev);
};

} // namespace correlation::decks
