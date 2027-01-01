/**
 * @file DftDeckDispatcher.cpp
 * @brief Implementation of unified 4-code DFT deck dispatch (CASTEP, VASP, QE, DMol3).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/DftDeckDispatcher.hpp"
#include "decks/DftPreflightValidator.hpp"
#include "decks/DmolDeckGenerator.hpp"
#include "decks/QeDeckGenerator.hpp"

#include <format>
#include <sstream>
#include <string>
#include <string_view>

namespace correlation::decks {

namespace {

[[nodiscard]] CastepPreset toCastepPreset(DftTaskType task) noexcept {
  switch (task) {
  case DftTaskType::Relax:
  case DftTaskType::CellRelax:
  case DftTaskType::TransitionState:
    return CastepPreset::GeometryOptimization;
  case DftTaskType::BandStructure:
    return CastepPreset::BandStructure;
  case DftTaskType::Dos:
    return CastepPreset::Dos;
  case DftTaskType::Phonon:
    return CastepPreset::Phonon;
  case DftTaskType::AIMD:
    return CastepPreset::AIMD;
  case DftTaskType::SinglePoint:
  case DftTaskType::Elastic:
    return CastepPreset::SinglePoint;
  }
  return CastepPreset::SinglePoint;
}

[[nodiscard]] VaspPreset toVaspPreset(DftTaskType task) noexcept {
  switch (task) {
  case DftTaskType::Relax:
  case DftTaskType::CellRelax:
  case DftTaskType::TransitionState:
    return VaspPreset::Relax;
  case DftTaskType::BandStructure:
    return VaspPreset::BandStructure;
  case DftTaskType::Dos:
    return VaspPreset::Dos;
  case DftTaskType::Phonon:
    return VaspPreset::Phonon;
  case DftTaskType::AIMD:
    return VaspPreset::AIMD;
  case DftTaskType::SinglePoint:
  case DftTaskType::Elastic:
    return VaspPreset::Static;
  }
  return VaspPreset::Static;
}

[[nodiscard]] std::string_view castepDispersionScheme(DispersionCorrection disp) noexcept {
  switch (disp) {
  case DispersionCorrection::None:
    return "";
  case DispersionCorrection::D2:
    return "G06";
  case DispersionCorrection::D3Zero:
    return "D3";
  case DispersionCorrection::D3BJ:
    return "D3-BJ";
  case DispersionCorrection::D4:
    return "D4";
  case DispersionCorrection::TS:
    return "TS";
  case DispersionCorrection::MBD:
    return "MBD*";
  }
  return "";
}

[[nodiscard]] int vaspIvdwTag(DispersionCorrection disp) noexcept {
  switch (disp) {
  case DispersionCorrection::None:
    return 0;
  case DispersionCorrection::D2:
    return 10;
  case DispersionCorrection::D3Zero:
    return 11;
  case DispersionCorrection::D3BJ:
    return 12;
  case DispersionCorrection::D4:
    return 13;
  case DispersionCorrection::TS:
    return 20;
  case DispersionCorrection::MBD:
    return 202;
  }
  return 0;
}

[[nodiscard]] int vaspIsmearTag(SmearingType smearing) noexcept {
  switch (smearing) {
  case SmearingType::Gaussian:
    return 0;
  case SmearingType::MethfesselPaxton:
    return 1;
  case SmearingType::MarzariVanderbilt:
    return 0;
  case SmearingType::FermiDirac:
    return -1;
  case SmearingType::Tetrahedron:
    return -5;
  }
  return 0;
}

[[nodiscard]] std::string_view vaspGgaTag(XcFunctional functional) noexcept {
  switch (functional) {
  case XcFunctional::PBEsol:
    return "PS";
  case XcFunctional::RPBE:
    return "RP";
  case XcFunctional::PBE:
  case XcFunctional::LDA:
  case XcFunctional::BLYP:
  case XcFunctional::SCAN:
  case XcFunctional::R2SCAN:
  case XcFunctional::HSE06:
  case XcFunctional::PBE0:
  case XcFunctional::B3LYP:
    return "PE";
  }
  return "PE";
}

[[nodiscard]] char hubbardShellChar(int angular_l) noexcept {
  switch (angular_l) {
  case 0:
    return 's';
  case 1:
    return 'p';
  case 2:
    return 'd';
  default:
    return 'f';
  }
}

void appendCastepExtensions(InputDeck &deck, const DftTaskSpec &spec) {
  const std::string param_key = spec.seed_name + ".param";
  const std::string cell_key = spec.seed_name + ".cell";

  if (const auto iter = deck.files.find(param_key); iter != deck.files.end()) {
    std::ostringstream extra;
    extra << std::format("elec_method        : {}\n", spec.castep.elec_method)
          << std::format("perc_extra_bands   : {:.1f}\n", spec.castep.perc_extra_bands)
          << std::format("opt_strategy       : {}\n", spec.castep.opt_strategy);
    if (const auto scheme = castepDispersionScheme(spec.dispersion); !scheme.empty()) {
      extra << "sedc_apply         : true\n"
            << std::format("sedc_scheme        : {}\n", scheme);
    }
    if (spec.solvation != SolvationModel::None) {
      extra << "implicit_solvent_apolar_term : false\n"
            << std::format("implicit_solvent_dielectric  : {:.3f}\n", spec.dielectric_constant);
    }
    for (const auto &[key, val] : spec.castep.raw_param_overrides) {
      extra << std::format("{:<19s}: {}\n", key, val);
    }
    iter->second += extra.str();
  }

  if (const auto iter = deck.files.find(cell_key); iter != deck.files.end()) {
    std::ostringstream extra;
    if (!spec.hubbard_u.empty()) {
      extra << "\n%BLOCK HUBBARD_U\neV\n";
      for (const auto &hub : spec.hubbard_u) {
        extra << std::format("  {} {}: {:.3f}\n", hub.species,
                             hubbardShellChar(hub.angular_momentum_l), hub.u_ev);
      }
      extra << "%ENDBLOCK HUBBARD_U\n";
    }
    for (const auto &[key, val] : spec.castep.raw_cell_overrides) {
      extra << std::format("{} : {}\n", key, val);
    }
    iter->second += extra.str();
  }
}

void appendVaspHubbard(std::ostringstream &extra, const core::Cell &cell, const DftTaskSpec &spec) {
  if (spec.hubbard_u.empty()) {
    return;
  }
  std::ostringstream ldaul;
  std::ostringstream ldauu;
  std::ostringstream ldauj;
  for (const auto &elem : cell.elementSpan()) {
    int angular_l = -1;
    double u_val = 0.0;
    double j_val = 0.0;
    for (const auto &hub : spec.hubbard_u) {
      if (hub.species == elem.symbol) {
        angular_l = hub.angular_momentum_l;
        u_val = hub.u_ev;
        j_val = hub.j_ev;
        break;
      }
    }
    ldaul << " " << angular_l;
    ldauu << std::format(" {:.2f}", u_val);
    ldauj << std::format(" {:.2f}", j_val);
  }
  extra << "LDAU   = .TRUE.\n"
        << "LDAUTYPE = 2\n"
        << "LDAUL  =" << ldaul.str() << "\n"
        << "LDAUU  =" << ldauu.str() << "\n"
        << "LDAUJ  =" << ldauj.str() << "\n";
}

void appendVaspExtensions(InputDeck &deck, const core::Cell &cell, const DftTaskSpec &spec) {
  const auto iter = deck.files.find("INCAR");
  if (iter == deck.files.end()) {
    return;
  }
  std::ostringstream extra;
  extra << std::format("ALGO   = {}\n", spec.vasp.algo)
        << std::format("LREAL  = {}\n", spec.vasp.lreal)
        << std::format("PREC   = {}\n", spec.vasp.prec)
        << std::format("LORBIT = {}\n", spec.vasp.lorbit);
  if (spec.task == DftTaskType::CellRelax) {
    extra << "ISIF   = 3\n";
  }
  if (const int ivdw = vaspIvdwTag(spec.dispersion); ivdw > 0) {
    extra << std::format("IVDW   = {}\n", ivdw);
  }
  if (spec.xc == XcFunctional::HSE06) {
    extra << "LHFCALC = .TRUE.\nHFSCREEN = 0.2\n";
  } else if (spec.xc == XcFunctional::PBE0) {
    extra << "LHFCALC = .TRUE.\n";
  } else if (spec.xc == XcFunctional::SCAN || spec.xc == XcFunctional::R2SCAN) {
    extra << std::format("METAGGA = {}\n", spec.xc == XcFunctional::R2SCAN ? "R2SCAN" : "SCAN");
  }
  if (spec.solvation != SolvationModel::None) {
    extra << "LSOL   = .TRUE.\n"
          << std::format("EB_K   = {:.3f}\n", spec.dielectric_constant);
  }
  appendVaspHubbard(extra, cell, spec);
  for (const auto &[key, val] : spec.vasp.raw_incar_overrides) {
    extra << std::format("{:<7s}= {}\n", key, val);
  }
  iter->second += extra.str();
}

std::expected<InputDeck, std::string> generateCastep(const core::Cell &cell,
                                                     const DftTaskSpec &spec) {
  CastepDeckSpec cspec;
  cspec.seed_name = spec.seed_name;
  cspec.preset = toCastepPreset(spec.task);
  cspec.xc_functional = std::string(toString(spec.xc));
  cspec.cutoff_energy_ev = spec.cutoff_energy_ev;
  cspec.kpoint_mp_spacing = spec.kpoint_spacing_inv_a;
  cspec.spin_polarized = (spec.spin != SpinMode::NonPolarized);
  cspec.spin_orbit_coupling = (spec.spin == SpinMode::SpinOrbit);
  cspec.calculate_stress = spec.calculate_stress;
  cspec.write_formatted_density = spec.castep.write_formatted_density;
  cspec.md_temperature_k = spec.md_temperature_k;
  cspec.md_timestep_fs = spec.md_timestep_fs;
  cspec.md_num_steps = spec.md_num_steps;
  cspec.symprec = spec.castep.symprec;

  auto deck = CastepDeckGenerator::generate(cell, cspec);
  if (!deck) {
    return deck;
  }
  appendCastepExtensions(*deck, spec);
  return deck;
}

std::expected<InputDeck, std::string> generateVasp(const core::Cell &cell,
                                                   const DftTaskSpec &spec) {
  VaspDeckSpec vspec;
  vspec.preset = toVaspPreset(spec.task);
  vspec.xc_functional = std::string(vaspGgaTag(spec.xc));
  vspec.encut_ev = spec.cutoff_energy_ev;
  vspec.kpoint_spacing = spec.kpoint_spacing_inv_a;
  vspec.ediff = spec.scf_energy_tol_ev;
  vspec.ediffg = -spec.force_tol_ev_a;
  vspec.ismear = vaspIsmearTag(spec.smearing);
  vspec.sigma_ev = spec.smearing_width_ev;
  vspec.spin_polarized = (spec.spin != SpinMode::NonPolarized);
  vspec.spin_orbit_coupling = (spec.spin == SpinMode::SpinOrbit);
  vspec.write_chgcar = spec.vasp.write_chgcar;
  vspec.write_locpot = spec.vasp.write_locpot;
  vspec.md_temperature_k = spec.md_temperature_k;
  vspec.md_timestep_fs = spec.md_timestep_fs;
  vspec.md_num_steps = spec.md_num_steps;

  auto deck = VaspDeckGenerator::generate(cell, vspec);
  if (!deck) {
    return deck;
  }
  appendVaspExtensions(*deck, cell, spec);
  return deck;
}

} // namespace

std::expected<InputDeck, std::string> DftDeckDispatcher::generate(const core::Cell &cell,
                                                                  const DftTaskSpec &spec) {
  const auto report = DftPreflightValidator::validate(cell, spec);
  if (report.hasErrors()) {
    return std::unexpected(report.diagnostics.front().message);
  }
  switch (spec.code) {
  case DftCode::CASTEP:
    return generateCastep(cell, spec);
  case DftCode::VASP:
    return generateVasp(cell, spec);
  case DftCode::QuantumEspresso:
    return QeDeckGenerator::generate(cell, spec);
  case DftCode::DMol3:
    return DmolDeckGenerator::generate(cell, spec);
  }
  return std::unexpected("Unsupported DFT code.");
}

} // namespace correlation::decks
