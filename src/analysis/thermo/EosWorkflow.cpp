/**
 * @file EosWorkflow.cpp
 * @brief Implementation of EosWorkflow directory scanner and fitter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/EosWorkflow.hpp"

#include "readers/FileReader.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <algorithm>
#include <vector>

namespace correlation::analysis::thermo {

namespace {

[[nodiscard]] std::optional<double> extractVolumeA3(const std::filesystem::path &subdir,
                                                    const results::CalculationResult &res) {
  if (res.trajectory.has_value() && res.trajectory->getFrameCount() > 0U) {
    return static_cast<double>(
        res.trajectory->getFrame(res.trajectory->getFrameCount() - 1U).volume());
  }
  if (!res.ionic_history.empty() && res.ionic_history.back().volume_a3 > 0.0) {
    return res.ionic_history.back().volume_a3;
  }
  for (const auto *name : {"CONTCAR", "POSCAR", "OUTCAR"}) {
    const auto candidate = subdir / name;
    if (std::filesystem::exists(candidate)) {
      try {
        const auto cell =
            readers::readStructure(candidate.string(), readers::FileType::Unknown, nullptr);
        if (cell.volume() > 0.0) {
          return static_cast<double>(cell.volume());
        }
      } catch (const std::exception & /*ex*/) {
        continue;
      }
    }
  }
  return std::nullopt;
}

} // namespace

std::expected<EosWorkflowResult, std::string>
EosWorkflow::fitDirectory(const std::filesystem::path &root_dir, EosModel model,
                          std::string_view seed) {
  if (!std::filesystem::is_directory(root_dir)) {
    return std::unexpected("EosWorkflow: not a directory: " + root_dir.string());
  }

  std::error_code dir_ec;
  std::vector<std::filesystem::path> subdirs;
  for (const auto &entry : std::filesystem::directory_iterator(root_dir, dir_ec)) {
    if (entry.is_directory()) {
      subdirs.push_back(entry.path());
    }
  }
  if (dir_ec) {
    return std::unexpected("EosWorkflow: failed to iterate directory: " + dir_ec.message());
  }
  std::ranges::sort(subdirs);

  EosWorkflowResult out{};
  const auto &factory = results::parsers::ResultParserFactory::instance();
  for (const auto &subdir : subdirs) {
    const auto parsed = factory.parseDirectory(subdir, seed);
    if (!parsed.has_value() || !parsed->total_energy_ev.has_value()) {
      continue;
    }
    const auto vol = extractVolumeA3(subdir, *parsed);
    if (!vol.has_value()) {
      continue;
    }
    out.points.push_back({.volume_a3 = *vol, .energy_ev = *parsed->total_energy_ev});
    out.source_directories.push_back(subdir.filename().string());
  }

  if (out.points.size() < 5U) {
    return std::unexpected("EosWorkflow: found only " + std::to_string(out.points.size()) +
                           " valid (V, E) subdirectories (need >= 5).");
  }

  auto fit_res = EquationOfStateFitter::fit(out.points, model);
  if (!fit_res) {
    return std::unexpected(fit_res.error());
  }
  out.fit = *fit_res;
  return out;
}

} // namespace correlation::analysis::thermo
