/**
 * @file QeDeckGenerator.cpp
 * @brief Implementation of Quantum ESPRESSO input deck generator for pw.x and companion tools.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/QeDeckGenerator.hpp"
#include "core/kspace/KPathGenerator.hpp"
#include "decks/DftPreflightValidator.hpp"
#include "decks/PpMetadataRegistry.hpp"
#include "physics/AtomicNumbers.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <numbers>
#include <sstream>
#include <string>
#include <string_view>

namespace correlation::decks {

namespace {

constexpr double EV_PER_RYDBERG = 13.605693122994;
constexpr double EV_A_TO_RY_BOHR = 0.0388937935;

[[nodiscard]] std::array<int, 3> computeKmesh(const core::Cell &cell, double spacing_inv_a) {
  const auto recip = core::kspace::KPathGenerator::reciprocalLattice(cell);
  std::array<int, 3> mesh{1, 1, 1};
  for (std::size_t idx = 0; idx < 3; ++idx) {
    const auto bx_val = static_cast<double>(recip[idx][0]);
    const auto by_val = static_cast<double>(recip[idx][1]);
    const auto bz_val = static_cast<double>(recip[idx][2]);
    const double norm = std::sqrt(bx_val * bx_val + by_val * by_val + bz_val * bz_val);
    const double raw = norm / (2.0 * std::numbers::pi * std::max(spacing_inv_a, 1e-4));
    mesh.at(idx) = std::max(1, static_cast<int>(std::ceil(raw)));
  }
  return mesh;
}

[[nodiscard]] std::string_view qeCalculationTag(DftTaskType task) noexcept {
  switch (task) {
  case DftTaskType::Relax:
    return "relax";
  case DftTaskType::CellRelax:
    return "vc-relax";
  case DftTaskType::AIMD:
    return "md";
  case DftTaskType::BandStructure:
    return "bands";
  case DftTaskType::Dos:
    return "nscf";
  case DftTaskType::SinglePoint:
  case DftTaskType::Phonon:
  case DftTaskType::Elastic:
  case DftTaskType::TransitionState:
    return "scf";
  }
  return "scf";
}

[[nodiscard]] std::string_view qeInputDftTag(XcFunctional functional) noexcept {
  switch (functional) {
  case XcFunctional::LDA:
    return "lda";
  case XcFunctional::PBE:
    return "pbe";
  case XcFunctional::PBEsol:
    return "pbesol";
  case XcFunctional::RPBE:
    return "rpbe";
  case XcFunctional::BLYP:
    return "blyp";
  case XcFunctional::SCAN:
    return "scan";
  case XcFunctional::R2SCAN:
    return "r2scan";
  case XcFunctional::HSE06:
    return "hse";
  case XcFunctional::PBE0:
    return "pbe0";
  case XcFunctional::B3LYP:
    return "b3lyp";
  }
  return "pbe";
}

[[nodiscard]] std::string_view qeVdwCorrTag(DispersionCorrection disp) noexcept {
  switch (disp) {
  case DispersionCorrection::None:
    return "";
  case DispersionCorrection::D2:
    return "grimme-d2";
  case DispersionCorrection::D3Zero:
  case DispersionCorrection::D3BJ:
    return "grimme-d3";
  case DispersionCorrection::D4:
    return "dft-d4";
  case DispersionCorrection::TS:
    return "ts-vdw";
  case DispersionCorrection::MBD:
    return "mbd_vdw";
  }
  return "";
}

[[nodiscard]] std::string_view qeSmearingTag(SmearingType smearing) noexcept {
  switch (smearing) {
  case SmearingType::Gaussian:
    return "gaussian";
  case SmearingType::MethfesselPaxton:
    return "mp";
  case SmearingType::MarzariVanderbilt:
    return "mv";
  case SmearingType::FermiDirac:
    return "fd";
  case SmearingType::Tetrahedron:
    return "tetrahedra";
  }
  return "gaussian";
}

void writeOverrides(std::ostream &out, const std::map<std::string, std::string> &overrides) {
  for (const auto &[key, val] : overrides) {
    out << std::format("  {} = {}\n", key, val);
  }
}

void writeControlNamelist(std::ostream &out, const DftTaskSpec &spec, std::string_view calc_mode) {
  out << "&CONTROL\n"
      << std::format("  calculation = '{}'\n", calc_mode)
      << std::format("  prefix = '{}'\n", spec.qe.prefix)
      << std::format("  pseudo_dir = '{}'\n", spec.qe.pseudo_dir)
      << std::format("  outdir = '{}'\n", spec.qe.outdir)
      << std::format("  tprnfor = {}\n", spec.calculate_stress || calc_mode != "scf" ? ".true." : ".false.")
      << std::format("  tstress = {}\n", spec.calculate_stress ? ".true." : ".false.");
  if (calc_mode == "relax" || calc_mode == "vc-relax") {
    out << std::format("  nstep = {}\n", spec.max_ionic_steps)
        << std::format("  forc_conv_thr = {:.6e}\n", spec.force_tol_ev_a * EV_A_TO_RY_BOHR);
  }
  if (calc_mode == "md") {
    out << std::format("  nstep = {}\n", spec.md_num_steps)
        << std::format("  dt = {:.2f}\n", spec.md_timestep_fs * 20.670686);
  }
  writeOverrides(out, spec.qe.raw_control_overrides);
  out << "/\n\n";
}

void writeSystemNamelist(std::ostream &out, const core::Cell &cell, const DftTaskSpec &spec,
                         double ecutwfc_ry, double ecutrho_ry) {
  out << "&SYSTEM\n"
      << "  ibrav = 0\n"
      << std::format("  nat = {}\n", cell.atomCount())
      << std::format("  ntyp = {}\n", cell.elementSpan().size())
      << std::format("  ecutwfc = {:.2f}\n", ecutwfc_ry)
      << std::format("  ecutrho = {:.2f}\n", ecutrho_ry)
      << std::format("  input_dft = '{}'\n", qeInputDftTag(spec.xc));

  if (spec.smearing == SmearingType::Tetrahedron) {
    out << "  occupations = 'tetrahedra'\n";
  } else {
    out << "  occupations = 'smearing'\n"
        << std::format("  smearing = '{}'\n", qeSmearingTag(spec.smearing))
        << std::format("  degauss = {:.5f}\n", spec.smearing_width_ev / EV_PER_RYDBERG);
  }

  if (spec.spin == SpinMode::Collinear) {
    out << "  nspin = 2\n";
    const auto elems = cell.elementSpan();
    for (std::size_t idx = 0; idx < elems.size(); ++idx) {
      const auto iter = spec.initial_magmoms.find(elems[idx].symbol);
      const double mag = (iter != spec.initial_magmoms.end()) ? iter->second : 0.5;
      out << std::format("  starting_magnetization({}) = {:.3f}\n", idx + 1, mag);
    }
  } else if (spec.spin == SpinMode::NonCollinear) {
    out << "  noncolin = .true.\n";
  } else if (spec.spin == SpinMode::SpinOrbit) {
    out << "  noncolin = .true.\n"
        << "  lspinorb = .true.\n";
  }

  const auto vdw = qeVdwCorrTag(spec.dispersion);
  if (!vdw.empty()) {
    out << std::format("  vdw_corr = '{}'\n", vdw);
  }
  writeOverrides(out, spec.qe.raw_system_overrides);
  out << "/\n\n";
}

void writeGeometryCards(std::ostream &out, const core::Cell &cell, const DftTaskSpec &spec,
                        const QeCutoffRecommendation &pseudo_rec) {
  out << "ATOMIC_SPECIES\n";
  for (const auto &entry : pseudo_rec.species_entries) {
    const double mass = physics::getAtomicMass(entry.symbol);
    out << std::format("  {:4s} {:10.5f} {}\n", entry.symbol, mass > 0.0 ? mass : 1.0,
                       entry.filename);
  }

  out << "\nCELL_PARAMETERS {angstrom}\n";
  const auto &lat = cell.latticeVectors();
  for (std::size_t row = 0; row < 3; ++row) {
    out << std::format("  {:16.10f} {:16.10f} {:16.10f}\n", static_cast<double>(lat[row][0]),
                       static_cast<double>(lat[row][1]), static_cast<double>(lat[row][2]));
  }

  out << "\nATOMIC_POSITIONS {crystal}\n";
  const auto &inv_lat = cell.inverseLatticeVectors();
  const auto atoms = cell.atomSpan();
  const bool has_sd = spec.selective_dynamics.enabled();
  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    const auto frac = inv_lat * atoms[idx].position();
    if (has_sd) {
      const auto &flags = spec.selective_dynamics.movable_flags[idx];
      out << std::format("  {:4s} {:14.9f} {:14.9f} {:14.9f} {} {} {}\n",
                         atoms[idx].element().symbol, static_cast<double>(frac.x()),
                         static_cast<double>(frac.y()), static_cast<double>(frac.z()),
                         flags[0] ? 1 : 0, flags[1] ? 1 : 0, flags[2] ? 1 : 0);
    } else {
      out << std::format("  {:4s} {:14.9f} {:14.9f} {:14.9f}\n", atoms[idx].element().symbol,
                         static_cast<double>(frac.x()), static_cast<double>(frac.y()),
                         static_cast<double>(frac.z()));
    }
  }
}

void writeKpointsCard(std::ostream &out, const core::Cell &cell, const DftTaskSpec &spec,
                      bool force_band_path, double spacing_scale = 1.0) {
  if (force_band_path) {
    const auto kpath = core::kspace::KPathGenerator::generate(cell, 20);
    if (kpath.has_value() && !kpath->segments.empty()) {
      struct QeKpt {
        std::array<double, 3> coords;
        int weight;
        std::string label;
      };
      std::vector<QeKpt> kpts;
      for (std::size_t idx = 0U; idx < kpath->segments.size(); ++idx) {
        const auto &seg = kpath->segments[idx];
        kpts.push_back(QeKpt{.coords = seg.start.coords, .weight = 20, .label = seg.start.label});
        const bool is_last = (idx + 1U == kpath->segments.size());
        const bool is_discontinuous =
            !is_last && (seg.end.label != kpath->segments[idx + 1U].start.label);
        if (is_last || is_discontinuous) {
          kpts.push_back(
              QeKpt{.coords = seg.end.coords, .weight = is_last ? 1 : 0, .label = seg.end.label});
        }
      }
      out << "\nK_POINTS {crystal_b}\n";
      out << std::format("  {}\n", kpts.size());
      for (const auto &kpt : kpts) {
        out << std::format("  {:10.6f} {:10.6f} {:10.6f} {:2d} ! {}\n", kpt.coords[0],
                           kpt.coords[1], kpt.coords[2], kpt.weight, kpt.label);
      }
      return;
    }
  }
  if (spec.gamma_only) {
    out << "\nK_POINTS {gamma}\n";
    return;
  }
  const auto mesh = computeKmesh(cell, spec.kpoint_spacing_inv_a * spacing_scale);
  out << "\nK_POINTS {automatic}\n"
      << std::format("  {} {} {} 0 0 0\n", mesh[0], mesh[1], mesh[2]);
}

[[nodiscard]] char angularShellLabel(int angular_l) noexcept {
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

[[nodiscard]] int inferPrincipalQuantumNumber(std::string_view species, int angular_l) noexcept {
  const int z_num = physics::atomicNumberFromSymbol(species);
  if (angular_l == 1) {
    if (z_num <= 10) {
      return 2;
    }
    if (z_num <= 18) {
      return 3;
    }
    if (z_num <= 36) {
      return 4;
    }
    return (z_num <= 54) ? 5 : 6;
  }
  if (angular_l == 2) {
    if (z_num <= 36) {
      return 3;
    }
    return (z_num <= 54) ? 4 : 5;
  }
  if (angular_l == 3) {
    return (z_num <= 86) ? 4 : 5;
  }
  return 1;
}

void writeHubbardCard(std::ostream &out, const DftTaskSpec &spec) {
  if (spec.hubbard_u.empty()) {
    return;
  }
  out << "\nHUBBARD {ortho-atomic}\n";
  for (const auto &hub : spec.hubbard_u) {
    const char shell = angularShellLabel(hub.angular_momentum_l);
    const int n_qn = inferPrincipalQuantumNumber(hub.species, hub.angular_momentum_l);
    const double u_eff = std::max(0.0, hub.u_ev - hub.j_ev);
    out << std::format("  U {}-{}{} {:.3f}\n", hub.species, n_qn, shell, u_eff);
  }
}

std::string buildPwInput(const core::Cell &cell, const DftTaskSpec &spec,
                         const QeCutoffRecommendation &pseudo_rec, std::string_view calc_mode,
                         bool band_path = false, double kspacing_scale = 1.0) {
  const double ecutwfc_ry = spec.cutoff_energy_ev / EV_PER_RYDBERG;
  const double ecutrho_ry = ecutwfc_ry * spec.qe.ecutrho_ratio;

  std::ostringstream out;
  writeControlNamelist(out, spec, calc_mode);
  writeSystemNamelist(out, cell, spec, ecutwfc_ry, ecutrho_ry);

  out << "&ELECTRONS\n"
      << std::format("  conv_thr = {:.3e}\n", spec.qe.conv_thr_ry)
      << std::format("  mixing_beta = {:.3f}\n", spec.qe.mixing_beta);
  writeOverrides(out, spec.qe.raw_electrons_overrides);
  out << "/\n\n";

  if (calc_mode == "relax" || calc_mode == "vc-relax") {
    out << "&IONS\n  ion_dynamics = 'bfgs'\n/\n\n";
  } else if (calc_mode == "md") {
    out << "&IONS\n  ion_dynamics = 'verlet'\n  ion_temperature = 'rescaling'\n"
        << std::format("  tempw = {:.1f}\n/\n\n", spec.md_temperature_k);
  }
  if (calc_mode == "vc-relax") {
    out << "&CELL\n  cell_dynamics = 'bfgs'\n"
        << std::format("  press_conv_thr = {:.3f}\n/\n\n", spec.stress_tol_gpa * 10.0);
  }

  writeGeometryCards(out, cell, spec, pseudo_rec);
  writeKpointsCard(out, cell, spec, band_path, kspacing_scale);
  writeHubbardCard(out, spec);
  return out.str();
}

std::string buildPseudoManifest(const QeCutoffRecommendation &pseudo_rec) {
  std::ostringstream out;
  out << "# Quantum ESPRESSO Pseudopotential Manifest (Correlation)\n";
  out << std::format("# Recommended ecutwfc >= {:.1f} Ry, ecutrho >= {:.1f} Ry\n",
                     pseudo_rec.ecutwfc_ry, pseudo_rec.ecutrho_ry);
  for (const auto &entry : pseudo_rec.species_entries) {
    out << std::format("{}  {}\n", entry.symbol, entry.filename);
  }
  return out.str();
}

} // namespace

std::expected<InputDeck, std::string> QeDeckGenerator::generate(const core::Cell &cell,
                                                                const DftTaskSpec &spec) {
  DftTaskSpec effective = spec;
  effective.code = DftCode::QuantumEspresso;
  const auto report = DftPreflightValidator::validate(cell, effective);
  if (report.hasErrors()) {
    return std::unexpected(report.diagnostics.front().message);
  }

  const auto profile = (effective.qe.pp_set == "sssp_precision")
                           ? QePseudoProfile::SsspPrecision
                           : QePseudoProfile::SsspEfficiency;
  const auto pseudo_rec = PpMetadataRegistry::recommendQeCutoffs(cell, profile);

  InputDeck deck;
  const std::string &seed = effective.seed_name;
  deck.files["PSEUDO.manifest"] = buildPseudoManifest(pseudo_rec);

  if (effective.task == DftTaskType::BandStructure) {
    deck.files[seed + ".scf.in"] = buildPwInput(cell, effective, pseudo_rec, "scf", false, 1.0);
    deck.files[seed + ".bands.in"] = buildPwInput(cell, effective, pseudo_rec, "bands", true, 1.0);
    deck.files[seed + ".bandsx.in"] = std::format(
        "&BANDS\n  prefix = '{}'\n  outdir = '{}'\n  filband = '{}.bands.dat'\n/\n",
        effective.qe.prefix, effective.qe.outdir, seed);
    return deck;
  }

  if (effective.task == DftTaskType::Dos) {
    deck.files[seed + ".scf.in"] = buildPwInput(cell, effective, pseudo_rec, "scf", false, 1.0);
    deck.files[seed + ".nscf.in"] = buildPwInput(cell, effective, pseudo_rec, "nscf", false, 0.5);
    deck.files[seed + ".dos.in"] = std::format(
        "&DOS\n  prefix = '{}'\n  outdir = '{}'\n  fildos = '{}.dos.dat'\n  DeltaE = 0.02\n/\n",
        effective.qe.prefix, effective.qe.outdir, seed);
    deck.files[seed + ".projwfc.in"] = std::format(
        "&PROJWFC\n  prefix = '{}'\n  outdir = '{}'\n  filpdos = '{}.pdos'\n  DeltaE = 0.02\n/\n",
        effective.qe.prefix, effective.qe.outdir, seed);
    return deck;
  }

  if (effective.task == DftTaskType::Phonon) {
    deck.files[seed + ".scf.in"] = buildPwInput(cell, effective, pseudo_rec, "scf", false, 1.0);
    deck.files[seed + ".ph.in"] = std::format(
        "Phonon calculation\n&INPUTPH\n  prefix = '{}'\n  outdir = '{}'\n  fildyn = '{}.dyn'\n"
        "  ldisp = .true.\n  nq1 = 2, nq2 = 2, nq3 = 2\n  tr2_ph = 1.0d-14\n/\n",
        effective.qe.prefix, effective.qe.outdir, seed);
    deck.files[seed + ".q2r.in"] = std::format(
        "&INPUT\n  fildyn = '{}.dyn'\n  zasr = 'crystal'\n  flfrc = '{}.fc'\n/\n", seed, seed);
    deck.files[seed + ".matdyn.in"] = std::format(
        "&INPUT\n  asr = 'crystal'\n  flfrc = '{}.fc'\n  flfrq = '{}.freq'\n  dos = .true.\n"
        "  fldos = '{}.phdos'\n  nk1 = 12, nk2 = 12, nk3 = 12\n/\n",
        seed, seed, seed);
    return deck;
  }

  const auto mode = qeCalculationTag(effective.task);
  deck.files[seed + ".pw.in"] = buildPwInput(cell, effective, pseudo_rec, mode, false, 1.0);
  if (effective.task == DftTaskType::SinglePoint) {
    deck.files[seed + ".pp.in"] = std::format(
        "&INPUTPP\n  prefix = '{}'\n  outdir = '{}'\n  filplot = '{}.charge'\n  plot_num = 0\n/\n"
        "&PLOT\n  iflag = 3\n  output_format = 6\n  fileout = '{}.cube'\n/\n",
        effective.qe.prefix, effective.qe.outdir, seed, seed);
  }
  return deck;
}

} // namespace correlation::decks
