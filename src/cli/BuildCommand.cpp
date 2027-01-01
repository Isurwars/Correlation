/**
 * @file BuildCommand.cpp
 * @brief Implementation of the `correlation-cli build` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/BuildCommand.hpp"
#include "utils/NumberParse.hpp"
#include "utils/TextParse.hpp"
#include "builders/StructureBuilders.hpp"
#include "readers/FileReader.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <expected>
#include <filesystem>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <string_view>

namespace correlation::cli {

namespace {

[[nodiscard]] std::expected<std::map<std::string, int>, std::string>
parseCompositionSpec(std::string_view spec) {
  std::map<std::string, int> comp;
  std::istringstream iss{std::string(spec)};
  std::string token;
  while (std::getline(iss, token, ',')) {
    const auto colon = token.find(':');
    if (colon == std::string::npos || colon == 0U || colon + 1U >= token.size()) {
      return std::unexpected("Invalid amorphous composition token '" + token +
                             "' (expected El:Count, e.g. Si:8,O:16)");
    }
    const std::string elem = token.substr(0U, colon);
    const int count = std::stoi(token.substr(colon + 1U));
    if (count <= 0) {
      return std::unexpected("Amorphous atom count must be > 0 for element '" + elem + "'");
    }
    comp[elem] += count;
  }
  if (comp.empty()) {
    return std::unexpected("Empty amorphous composition specification");
  }
  return comp;
}

[[nodiscard]] std::expected<core::Cell, std::string>
applyInterstitial(const core::Cell &cell, std::string_view spec) {
  const auto colon = spec.find(':');
  if (colon == std::string_view::npos || colon == 0U || colon + 1U >= spec.size()) {
    return std::unexpected("Invalid --interstitial spec (expected Elem:auto or Elem:fx,fy,fz)");
  }
  const std::string elem(spec.substr(0U, colon));
  const std::string target(spec.substr(colon + 1U));
  if (target == "auto") {
    return builders::DefectBuilder::insertOptimalInterstitial(cell, elem);
  }
  std::array<double, 3> frac{0.0, 0.0, 0.0};
  std::istringstream iss(target);
  std::string part;
  size_t idx = 0U;
  while (std::getline(iss, part, ',') && idx < 3U) {
    const auto parsed = correlation::utils::parseDouble(correlation::utils::trimView(part));
    if (!parsed) {
      return std::unexpected("Invalid interstitial coordinate value: " + part);
    }
    frac.at(idx++) = *parsed;
  }
  if (idx != 3U) {
    return std::unexpected("Interstitial coordinates require 3 comma-separated values");
  }
  return builders::DefectBuilder::insertInterstitial(cell, elem, frac);
}

[[nodiscard]] std::expected<core::Cell, std::string>
applyPointDefects(core::Cell cell, const BuildCommandOptions &opts) {
  if (opts.vacancy_index >= 0) {
    auto res =
        builders::DefectBuilder::createVacancy(cell, static_cast<size_t>(opts.vacancy_index));
    if (!res) {
      return std::unexpected(res.error());
    }
    cell = std::move(*res);
  }
  if (!opts.substitute_spec.empty()) {
    const auto colon = opts.substitute_spec.find(':');
    if (colon == std::string::npos || colon == 0U || colon + 1U >= opts.substitute_spec.size()) {
      return std::unexpected("Invalid --substitute spec (expected idx:Elem, e.g. 0:Ge)");
    }
    const auto idx = static_cast<size_t>(std::stoul(opts.substitute_spec.substr(0U, colon)));
    const std::string elem = opts.substitute_spec.substr(colon + 1U);
    auto res = builders::DefectBuilder::substituteAtom(cell, idx, elem);
    if (!res) {
      return std::unexpected(res.error());
    }
    cell = std::move(*res);
  }
  if (!opts.interstitial_spec.empty()) {
    return applyInterstitial(cell, opts.interstitial_spec);
  }
  return cell;
}

[[nodiscard]] std::expected<core::Cell, std::string>
buildInitialCell(const BuildCommandOptions &opts) {
  if (!opts.amorphous_spec.empty()) {
    auto comp = parseCompositionSpec(opts.amorphous_spec);
    if (!comp) {
      return std::unexpected(comp.error());
    }
    builders::AmorphousSpec spec{};
    spec.composition = std::move(*comp);
    spec.target_density_g_cm3 = opts.amorphous_density;
    spec.min_distance_a = opts.amorphous_min_dist;
    spec.seed = opts.seed;
    return builders::AmorphousBuilder::build(spec);
  }
  if (opts.input_file.empty()) {
    return std::unexpected("Provide an input structure file or --amorphous composition");
  }
  return readers::readStructureExpected(opts.input_file);
}

[[nodiscard]] const writers::structure::BaseStructureWriter *
resolveWriter(const BuildCommandOptions &opts) {
  const auto &factory = writers::structure::StructureWriterFactory::instance();
  if (!opts.to_format.empty()) {
    return factory.getWriterForFormat(opts.to_format);
  }
  const std::filesystem::path out_path(opts.output_file);
  if (const std::string ext = out_path.extension().string(); !ext.empty()) {
    if (const auto *writer = factory.getWriterForExtension(ext); writer != nullptr) {
      return writer;
    }
  }
  std::string fname = out_path.filename().string();
  std::ranges::transform(fname, fname.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  if (fname == "poscar" || fname == "contcar") {
    return factory.getWriterForFormat("poscar");
  }
  return factory.getWriterForFormat("extxyz");
}

} // namespace

int executeBuild(const BuildCommandOptions &opts) {
  try {
    auto cell_res = buildInitialCell(opts);
    if (!cell_res) {
      std::cerr << "Error: " << cell_res.error() << "\n";
      return 1;
    }
    core::Cell cell = std::move(*cell_res);

    if (opts.supercell[0] > 0 && opts.supercell[1] > 0 && opts.supercell[2] > 0) {
      const std::array<std::array<int, 3>, 3> mat{{
          {opts.supercell[0], 0, 0},
          {0, opts.supercell[1], 0},
          {0, 0, opts.supercell[2]},
      }};
      auto res = builders::SupercellBuilder::build(cell, mat);
      if (!res) {
        std::cerr << "Error: " << res.error() << "\n";
        return 1;
      }
      cell = std::move(*res);
    }

    if (opts.slab_miller[0] != 0 || opts.slab_miller[1] != 0 || opts.slab_miller[2] != 0) {
      builders::SlabSpec spec{};
      spec.miller = opts.slab_miller;
      spec.layers = opts.slab_layers;
      spec.vacuum_a = opts.slab_vacuum_a;
      auto res = builders::SlabBuilder::build(cell, spec);
      if (!res) {
        std::cerr << "Error: " << res.error() << "\n";
        return 1;
      }
      cell = std::move(*res);
    }

    auto defect_res = applyPointDefects(std::move(cell), opts);
    if (!defect_res) {
      std::cerr << "Error: " << defect_res.error() << "\n";
      return 1;
    }
    cell = std::move(*defect_res);

    if (opts.isotropic_strain != 0.0) {
      const double eps = opts.isotropic_strain;
      const std::array<std::array<double, 3>, 3> strain{{
          {eps, 0.0, 0.0},
          {0.0, eps, 0.0},
          {0.0, 0.0, eps},
      }};
      auto res = builders::StrainSeriesBuilder::applyStrainTensor(cell, strain);
      if (!res) {
        std::cerr << "Error: " << res.error() << "\n";
        return 1;
      }
      cell = std::move(*res);
    }

    const auto *writer = resolveWriter(opts);
    if (writer == nullptr) {
      std::cerr << "Error: unsupported output format for '" << opts.output_file << "'\n";
      return 1;
    }
    writer->write(opts.output_file, cell, {});
    std::cout << "Built structure (" << cell.atomCount() << " atoms) -> " << opts.output_file
              << "\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
}

} // namespace correlation::cli
