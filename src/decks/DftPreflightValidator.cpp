/**
 * @file DftPreflightValidator.cpp
 * @brief Implementation of pre-flight physics and parameter sanity checks for DFT specs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/DftPreflightValidator.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <format>
#include <string_view>

namespace correlation::decks {

namespace {

void addDiag(PreflightReport &report, PreflightSeverity severity, std::string code,
             std::string message) {
  report.diagnostics.push_back(
      PreflightDiagnostic{.severity = severity, .code = std::move(code), .message = std::move(message)});
}

[[nodiscard]] bool isValidSeedName(std::string_view seed) noexcept {
  if (seed.empty()) {
    return false;
  }
  return std::ranges::all_of(seed, [](unsigned char chr) {
    return std::isalnum(chr) != 0 || chr == '_' || chr == '-' || chr == '.';
  });
}

[[nodiscard]] bool cellHasSpecies(const core::Cell &cell, std::string_view symbol) {
  return std::ranges::any_of(
      cell.elementSpan(), [symbol](const core::Element &elem) { return elem.symbol == symbol; });
}

void validateGeometry(const core::Cell &cell, const DftTaskSpec &spec, PreflightReport &report) {
  if (cell.isEmpty()) {
    addDiag(report, PreflightSeverity::Error, "ERR_EMPTY_CELL", "Structure cell contains no atoms.");
  }
  const auto vol = static_cast<double>(cell.volume());
  if (!std::isfinite(vol) || vol <= 0.0) {
    addDiag(report, PreflightSeverity::Error, "ERR_INVALID_VOLUME",
            "Cell volume must be finite and strictly positive.");
  }
  if (!isValidSeedName(spec.seed_name)) {
    addDiag(report, PreflightSeverity::Error, "ERR_INVALID_SEED",
            "Seed name must be non-empty and contain only alphanumeric, '_', '-', or '.' chars.");
  }
  if (spec.selective_dynamics.enabled() &&
      spec.selective_dynamics.movable_flags.size() != cell.atomCount()) {
    addDiag(report, PreflightSeverity::Error, "ERR_SELECTIVE_DYNAMICS_SIZE",
            std::format("Selective dynamics flag count ({}) does not match atom count ({}).",
                        spec.selective_dynamics.movable_flags.size(), cell.atomCount()));
  }
}

void validateCutoffAndKmesh(const core::Cell &cell, const DftTaskSpec &spec,
                            PreflightReport &report) {
  if (spec.code != DftCode::DMol3) {
    if (!std::isfinite(spec.cutoff_energy_ev) || spec.cutoff_energy_ev <= 0.0) {
      addDiag(report, PreflightSeverity::Error, "ERR_INVALID_CUTOFF",
              "Plane-wave cutoff energy must be finite and positive.");
    } else if (spec.cutoff_energy_ev < 300.0) {
      addDiag(report, PreflightSeverity::Warning, "WARN_LOW_CUTOFF",
              std::format("Cutoff energy {:.1f} eV is below 300 eV and may be underconverged.",
                          spec.cutoff_energy_ev));
    }
  }
  if (!spec.gamma_only &&
      (!std::isfinite(spec.kpoint_spacing_inv_a) || spec.kpoint_spacing_inv_a <= 0.0)) {
    addDiag(report, PreflightSeverity::Error, "ERR_INVALID_KSPACING",
            "k-point spacing must be finite and strictly positive.");
  }
  if (spec.gamma_only) {
    const auto &lattice_params = cell.latticeParameters();
    const double min_len = std::min({static_cast<double>(lattice_params[0]),
                                     static_cast<double>(lattice_params[1]),
                                     static_cast<double>(lattice_params[2])});
    if (min_len > 0.0 && min_len < 8.0) {
      addDiag(report, PreflightSeverity::Warning, "WARN_GAMMA_SMALL_CELL",
              std::format("Gamma-only sampling requested for a small lattice vector ({:.2f} A).",
                          min_len));
    }
  }
}

void validateSmearingAndTolerances(const DftTaskSpec &spec, PreflightReport &report) {
  if (!std::isfinite(spec.smearing_width_ev) || spec.smearing_width_ev <= 0.0) {
    addDiag(report, PreflightSeverity::Error, "ERR_INVALID_SMEARING",
            "Smearing width must be finite and strictly positive.");
  }
  if (spec.smearing == SmearingType::Tetrahedron &&
      (spec.task == DftTaskType::Relax || spec.task == DftTaskType::CellRelax ||
       spec.task == DftTaskType::AIMD)) {
    addDiag(report, PreflightSeverity::Warning, "WARN_TETRAHEDRON_FORCES",
            "Tetrahedron smearing is not recommended for ionic relaxations or AIMD forces.");
  }
  if (!std::isfinite(spec.scf_energy_tol_ev) || spec.scf_energy_tol_ev <= 0.0 ||
      !std::isfinite(spec.force_tol_ev_a) || spec.force_tol_ev_a <= 0.0) {
    addDiag(report, PreflightSeverity::Error, "ERR_INVALID_TOLERANCE",
            "SCF energy and force convergence tolerances must be finite and positive.");
  }
  if (spec.task == DftTaskType::AIMD &&
      (!std::isfinite(spec.md_temperature_k) || spec.md_temperature_k <= 0.0 ||
       !std::isfinite(spec.md_timestep_fs) || spec.md_timestep_fs <= 0.0 ||
       spec.md_num_steps <= 0)) {
    addDiag(report, PreflightSeverity::Error, "ERR_INVALID_MD_PARAMS",
            "AIMD temperature, timestep, and step count must be finite and strictly positive.");
  }
}

void validateHubbardAndSpin(const core::Cell &cell, const DftTaskSpec &spec,
                            PreflightReport &report) {
  if (spec.spin == SpinMode::NonPolarized && !spec.initial_magmoms.empty()) {
    addDiag(report, PreflightSeverity::Warning, "WARN_MAGMOMS_IGNORED",
            "Initial magnetic moments are set while spin mode is NonPolarized.");
  }
  for (const auto &hub : spec.hubbard_u) {
    if (hub.angular_momentum_l < 0 || hub.angular_momentum_l > 3) {
      addDiag(report, PreflightSeverity::Error, "ERR_HUBBARD_INVALID_L",
              std::format("Invalid Hubbard angular momentum l={} for '{}'.", hub.angular_momentum_l,
                          hub.species));
    }
    if (!std::isfinite(hub.u_ev) || !std::isfinite(hub.j_ev) || hub.u_ev < 0.0 || hub.j_ev < 0.0) {
      addDiag(report, PreflightSeverity::Error, "ERR_HUBBARD_INVALID_VALUE",
              std::format("Hubbard U/J values for '{}' must be finite and non-negative.",
                          hub.species));
    }
    if (!cell.isEmpty() && !cellHasSpecies(cell, hub.species)) {
      addDiag(report, PreflightSeverity::Warning, "WARN_HUBBARD_UNKNOWN_SPECIES",
              std::format("Hubbard U species '{}' is not present in the cell.", hub.species));
    }
  }
  if (!spec.hubbard_u.empty() && spec.code == DftCode::DMol3) {
    addDiag(report, PreflightSeverity::Warning, "WARN_DMOL_HUBBARD_UNSUPPORTED",
            "DFT+U is not natively supported by DMol3; Hubbard U entries will be omitted.");
  }
}

void validateCodeSpecific(const DftTaskSpec &spec, PreflightReport &report) {
  if (isHybridFunctional(spec.xc) &&
      (spec.task == DftTaskType::AIMD || spec.task == DftTaskType::Phonon)) {
    addDiag(report, PreflightSeverity::Warning, "WARN_HYBRID_EXPENSIVE_TASK",
            std::format("Hybrid functional {} with {} is computationally expensive.",
                        toString(spec.xc), toString(spec.task)));
  }
  if (spec.code == DftCode::QuantumEspresso) {
    if (!std::isfinite(spec.qe.ecutrho_ratio) || spec.qe.ecutrho_ratio < 4.0) {
      addDiag(report, PreflightSeverity::Error, "ERR_QE_ECUTRHO_RATIO",
              "QE ecutrho_ratio must be finite and >= 4.0.");
    }
    if (!std::isfinite(spec.qe.mixing_beta) || spec.qe.mixing_beta <= 0.0 ||
        spec.qe.mixing_beta > 1.0) {
      addDiag(report, PreflightSeverity::Error, "ERR_QE_MIXING_BETA",
              "QE mixing_beta must be in (0, 1].");
    }
  }
  if (spec.code == DftCode::DMol3 && spec.spin == SpinMode::SpinOrbit &&
      spec.dmol.core_treatment == "all") {
    addDiag(report, PreflightSeverity::Warning, "WARN_DMOL_SOC_CORE",
            "DMol3 Spin-Orbit coupling typically requires relativistic core treatment (dspp/vpsr).");
  }
  if (spec.solvation != SolvationModel::None &&
      (!std::isfinite(spec.dielectric_constant) || spec.dielectric_constant <= 1.0)) {
    addDiag(report, PreflightSeverity::Error, "ERR_INVALID_DIELECTRIC",
            "Implicit solvation dielectric constant must be finite and > 1.0.");
  }
}

} // namespace

bool PreflightReport::hasErrors() const noexcept {
  return std::ranges::any_of(diagnostics, [](const PreflightDiagnostic &diag) {
    return diag.severity == PreflightSeverity::Error;
  });
}

bool PreflightReport::hasWarnings() const noexcept {
  return std::ranges::any_of(diagnostics, [](const PreflightDiagnostic &diag) {
    return diag.severity == PreflightSeverity::Warning;
  });
}

PreflightReport DftPreflightValidator::validate(const core::Cell &cell, const DftTaskSpec &spec) {
  PreflightReport report;
  validateGeometry(cell, spec, report);
  validateCutoffAndKmesh(cell, spec, report);
  validateSmearingAndTolerances(spec, report);
  validateHubbardAndSpin(cell, spec, report);
  validateCodeSpecific(spec, report);
  return report;
}

} // namespace correlation::decks
