/**
 * @file DftTaskSpec.cpp
 * @brief String serialization and parsing helpers for layered DFT task specifications.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/DftTaskSpec.hpp"

#include <algorithm>
#include <cctype>
#include <format>

namespace correlation::decks {

namespace {

[[nodiscard]] std::string toLowerCopy(std::string_view input) {
  std::string out(input);
  std::ranges::transform(
      out, out.begin(), [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return out;
}

} // namespace

std::string_view toString(DftCode code) noexcept {
  switch (code) {
  case DftCode::CASTEP:
    return "castep";
  case DftCode::VASP:
    return "vasp";
  case DftCode::QuantumEspresso:
    return "qe";
  case DftCode::DMol3:
    return "dmol3";
  }
  return "unknown";
}

std::string_view toString(DftTaskType task) noexcept {
  switch (task) {
  case DftTaskType::SinglePoint:
    return "singlepoint";
  case DftTaskType::Relax:
    return "relax";
  case DftTaskType::CellRelax:
    return "cell_relax";
  case DftTaskType::BandStructure:
    return "bands";
  case DftTaskType::Dos:
    return "dos";
  case DftTaskType::Phonon:
    return "phonon";
  case DftTaskType::AIMD:
    return "aimd";
  case DftTaskType::Elastic:
    return "elastic";
  case DftTaskType::TransitionState:
    return "transition_state";
  }
  return "unknown";
}

std::string_view toString(XcFunctional functional) noexcept {
  switch (functional) {
  case XcFunctional::LDA:
    return "LDA";
  case XcFunctional::PBE:
    return "PBE";
  case XcFunctional::PBEsol:
    return "PBEsol";
  case XcFunctional::RPBE:
    return "RPBE";
  case XcFunctional::BLYP:
    return "BLYP";
  case XcFunctional::SCAN:
    return "SCAN";
  case XcFunctional::R2SCAN:
    return "r2SCAN";
  case XcFunctional::HSE06:
    return "HSE06";
  case XcFunctional::PBE0:
    return "PBE0";
  case XcFunctional::B3LYP:
    return "B3LYP";
  }
  return "PBE";
}

std::string_view toString(DispersionCorrection disp) noexcept {
  switch (disp) {
  case DispersionCorrection::None:
    return "none";
  case DispersionCorrection::D2:
    return "d2";
  case DispersionCorrection::D3Zero:
    return "d3_zero";
  case DispersionCorrection::D3BJ:
    return "d3_bj";
  case DispersionCorrection::D4:
    return "d4";
  case DispersionCorrection::TS:
    return "ts";
  case DispersionCorrection::MBD:
    return "mbd";
  }
  return "none";
}

std::string_view toString(SpinMode spin) noexcept {
  switch (spin) {
  case SpinMode::NonPolarized:
    return "non_polarized";
  case SpinMode::Collinear:
    return "collinear";
  case SpinMode::NonCollinear:
    return "non_collinear";
  case SpinMode::SpinOrbit:
    return "spin_orbit";
  }
  return "non_polarized";
}

std::expected<DftCode, std::string> parseDftCode(std::string_view text) {
  const std::string lower = toLowerCopy(text);
  if (lower == "castep") {
    return DftCode::CASTEP;
  }
  if (lower == "vasp") {
    return DftCode::VASP;
  }
  if (lower == "qe" || lower == "quantum_espresso" || lower == "quantumespresso") {
    return DftCode::QuantumEspresso;
  }
  if (lower == "dmol" || lower == "dmol3") {
    return DftCode::DMol3;
  }
  return std::unexpected(std::format("Unknown DFT code '{}'", text));
}

std::expected<DftTaskType, std::string> parseDftTaskType(std::string_view text) {
  const std::string lower = toLowerCopy(text);
  if (lower == "singlepoint" || lower == "single_point" || lower == "static" || lower == "scf") {
    return DftTaskType::SinglePoint;
  }
  if (lower == "relax" || lower == "opt" || lower == "geomopt") {
    return DftTaskType::Relax;
  }
  if (lower == "cell_relax" || lower == "vc-relax" || lower == "vcrelax") {
    return DftTaskType::CellRelax;
  }
  if (lower == "bands" || lower == "bandstructure" || lower == "band_structure") {
    return DftTaskType::BandStructure;
  }
  if (lower == "dos" || lower == "pdos") {
    return DftTaskType::Dos;
  }
  if (lower == "phonon" || lower == "phonons") {
    return DftTaskType::Phonon;
  }
  if (lower == "aimd" || lower == "md") {
    return DftTaskType::AIMD;
  }
  if (lower == "elastic") {
    return DftTaskType::Elastic;
  }
  if (lower == "ts" || lower == "neb" || lower == "transition_state") {
    return DftTaskType::TransitionState;
  }
  return std::unexpected(std::format("Unknown DFT task '{}'", text));
}

std::expected<XcFunctional, std::string> parseXcFunctional(std::string_view text) {
  const std::string lower = toLowerCopy(text);
  if (lower == "lda" || lower == "pz" || lower == "ca") {
    return XcFunctional::LDA;
  }
  if (lower == "pbe" || lower == "pe") {
    return XcFunctional::PBE;
  }
  if (lower == "pbesol" || lower == "ps") {
    return XcFunctional::PBEsol;
  }
  if (lower == "rpbe" || lower == "rp") {
    return XcFunctional::RPBE;
  }
  if (lower == "blyp") {
    return XcFunctional::BLYP;
  }
  if (lower == "scan") {
    return XcFunctional::SCAN;
  }
  if (lower == "r2scan") {
    return XcFunctional::R2SCAN;
  }
  if (lower == "hse06" || lower == "hse") {
    return XcFunctional::HSE06;
  }
  if (lower == "pbe0") {
    return XcFunctional::PBE0;
  }
  if (lower == "b3lyp") {
    return XcFunctional::B3LYP;
  }
  return std::unexpected(std::format("Unknown XC functional '{}'", text));
}

bool isHybridFunctional(XcFunctional functional) noexcept {
  return functional == XcFunctional::HSE06 || functional == XcFunctional::PBE0 ||
         functional == XcFunctional::B3LYP;
}

} // namespace correlation::decks
