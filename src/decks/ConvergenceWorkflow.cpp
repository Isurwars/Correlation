/**
 * @file ConvergenceWorkflow.cpp
 * @brief Implementation of VASP/CASTEP ENCUT & k-spacing convergence sweep generator and analyzer.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/ConvergenceWorkflow.hpp"

#include "results/parsers/ResultParserFactory.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>

namespace correlation::decks {

namespace {

[[nodiscard]] std::string formatSweepSubdir(ConvergenceSweepKind kind, double value) {
  std::ostringstream oss;
  oss.imbue(std::locale::classic());
  if (kind == ConvergenceSweepKind::CutoffEnergy) {
    oss << "encut_" << std::fixed << std::setprecision(0) << value;
  } else {
    oss << "kspacing_" << std::fixed << std::setprecision(4) << value;
  }
  return oss.str();
}

[[nodiscard]] std::optional<double> parseSubdirParameter(const std::string &dirname,
                                                         ConvergenceSweepKind kind) {
  const std::string_view expected_prefix =
      (kind == ConvergenceSweepKind::CutoffEnergy) ? "encut_" : "kspacing_";
  if (!dirname.starts_with(expected_prefix)) {
    return std::nullopt;
  }
  try {
    std::size_t parsed_len = 0U;
    const std::string num_str = dirname.substr(expected_prefix.size());
    const double val = std::stod(num_str, &parsed_len);
    if (parsed_len == num_str.size() && std::isfinite(val) && val > 0.0) {
      return val;
    }
  } catch (const std::exception & /*ex*/) {
    return std::nullopt;
  }
  return std::nullopt;
}

[[nodiscard]] std::size_t inferAtomCount(const results::CalculationResult &res) noexcept {
  if (res.trajectory.has_value() && res.trajectory->getFrameCount() > 0U) {
    const std::size_t cnt = res.trajectory->getFrames().front().atomCount();
    if (cnt > 0U) {
      return cnt;
    }
  }
  if (!res.forces_ev_a.empty()) {
    return res.forces_ev_a.size();
  }
  return 1U;
}

[[nodiscard]] std::optional<double>
findFirstConvergedValue(const std::vector<ConvergencePoint> &points, double tol_mev) noexcept {
  if (points.size() < 2U) {
    return std::nullopt;
  }
  // Stop before points.back() (the reference point where dE == 0 identically) so convergence
  // requires at least two consecutive tightest points within tolerance.
  for (std::size_t idx = 0U; idx + 1U < points.size(); ++idx) {
    bool all_within = true;
    for (std::size_t tail = idx; tail < points.size(); ++tail) {
      if (std::abs(points[tail].delta_energy_mev_per_atom) > tol_mev) {
        all_within = false;
        break;
      }
    }
    if (all_within) {
      return points[idx].parameter_value;
    }
  }
  return std::nullopt;
}

} // namespace

std::expected<InputDeck, std::string>
ConvergenceWorkflow::generateSweep(const core::Cell &cell, const ConvergenceSweepSpec &spec) {
  if (cell.isEmpty()) {
    return std::unexpected("ConvergenceWorkflow: input Cell has zero atoms.");
  }
  if (spec.values.empty()) {
    return std::unexpected("ConvergenceWorkflow: sweep values list is empty.");
  }

  InputDeck tree{};
  for (const double val : spec.values) {
    if (!std::isfinite(val) || val <= 0.0) {
      return std::unexpected("ConvergenceWorkflow: all sweep parameter values must be > 0.");
    }
    std::expected<InputDeck, std::string> sub_deck;
    if (spec.code == ConvergenceCode::VASP) {
      VaspDeckSpec vasp = spec.vasp_base;
      vasp.preset = VaspPreset::Static;
      if (spec.kind == ConvergenceSweepKind::CutoffEnergy) {
        vasp.encut_ev = val;
      } else {
        vasp.kpoint_spacing = val;
      }
      sub_deck = VaspDeckGenerator::generate(cell, vasp);
    } else {
      CastepDeckSpec castep = spec.castep_base;
      castep.preset = CastepPreset::SinglePoint;
      if (spec.kind == ConvergenceSweepKind::CutoffEnergy) {
        castep.cutoff_energy_ev = val;
      } else {
        castep.kpoint_mp_spacing = val;
      }
      sub_deck = CastepDeckGenerator::generate(cell, castep);
    }
    if (!sub_deck.has_value()) {
      return std::unexpected(sub_deck.error());
    }
    const std::string prefix = formatSweepSubdir(spec.kind, val) + "/";
    for (const auto &[rel_path, content] : sub_deck->files) {
      tree.files[prefix + rel_path] = content;
    }
  }
  return tree;
}

std::expected<ConvergenceAnalysisResult, std::string>
ConvergenceWorkflow::analyzeDirectory(const std::filesystem::path &root_dir,
                                      ConvergenceSweepKind kind,
                                      double energy_tolerance_mev_per_atom, std::string_view seed) {
  std::error_code dir_ec;
  if (!std::filesystem::is_directory(root_dir, dir_ec) || dir_ec) {
    return std::unexpected("ConvergenceWorkflow: not a directory: " + root_dir.string());
  }
  if (!std::isfinite(energy_tolerance_mev_per_atom) || energy_tolerance_mev_per_atom <= 0.0) {
    return std::unexpected("ConvergenceWorkflow: energy tolerance must be > 0.");
  }

  std::vector<std::filesystem::path> subdirs;
  for (const auto &entry : std::filesystem::directory_iterator(root_dir, dir_ec)) {
    std::error_code entry_ec;
    if (entry.is_directory(entry_ec) && !entry_ec) {
      subdirs.push_back(entry.path());
    }
  }
  if (dir_ec) {
    return std::unexpected("ConvergenceWorkflow: directory iteration failed: " + dir_ec.message());
  }

  const auto &factory = results::parsers::ResultParserFactory::instance();
  ConvergenceAnalysisResult out{};
  out.kind = kind;
  out.energy_tolerance_mev_per_atom = energy_tolerance_mev_per_atom;

  for (const auto &subdir : subdirs) {
    const std::string dirname = subdir.filename().string();
    const auto param_opt = parseSubdirParameter(dirname, kind);
    if (!param_opt.has_value()) {
      continue;
    }
    const auto parsed = factory.parseDirectory(subdir, seed);
    if (!parsed.has_value() || !parsed->total_energy_ev.has_value()) {
      continue;
    }
    const std::size_t natoms = inferAtomCount(*parsed);
    const double total_e = parsed->total_energy_ev.value();
    out.points.push_back(ConvergencePoint{
        .parameter_value = param_opt.value(),
        .total_energy_ev = total_e,
        .energy_per_atom_ev = total_e / static_cast<double>(natoms),
        .delta_energy_mev_per_atom = 0.0,
        .max_force_ev_a = parsed->maxForceMagnitude(),
        .source_dir = dirname,
    });
  }

  if (out.points.size() < 2U) {
    return std::unexpected(
        "ConvergenceWorkflow: need at least 2 parsed convergence subdirectories.");
  }

  // Sort from coarsest to tightest so the final point is the tightest reference.
  std::ranges::sort(out.points, [kind](const ConvergencePoint &lhs, const ConvergencePoint &rhs) {
    if (kind == ConvergenceSweepKind::CutoffEnergy) {
      return lhs.parameter_value < rhs.parameter_value;
    }
    return lhs.parameter_value > rhs.parameter_value;
  });

  const double ref_energy = out.points.back().energy_per_atom_ev;
  out.reference_value = out.points.back().parameter_value;
  for (auto &point : out.points) {
    point.delta_energy_mev_per_atom = (point.energy_per_atom_ev - ref_energy) * 1000.0;
  }
  out.converged_value = findFirstConvergedValue(out.points, energy_tolerance_mev_per_atom);
  return out;
}

} // namespace correlation::decks
