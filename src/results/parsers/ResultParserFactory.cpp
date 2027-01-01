/**
 * @file ResultParserFactory.cpp
 * @brief Implementation of ResultParserFactory and directory-level calculation aggregation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/ResultParserFactory.hpp"

#include "results/parsers/CastepBandsParser.hpp"
#include "results/parsers/CastepBinaryParsers.hpp"
#include "results/parsers/CastepDensityReader.hpp"
#include "results/parsers/CastepGeomParser.hpp"
#include "results/parsers/CastepMagresParser.hpp"
#include "results/parsers/CastepOutputParser.hpp"
#include "results/parsers/CastepPdosParser.hpp"
#include "results/parsers/CastepPhononParser.hpp"
#include "results/parsers/CubeVolumetricReader.hpp"
#include "results/parsers/DmolElectronicParser.hpp"
#include "results/parsers/DmolGrdReader.hpp"
#include "results/parsers/DmolOutputParser.hpp"
#include "results/parsers/LammpsFixAveParser.hpp"
#include "results/parsers/LammpsLogParser.hpp"
#include "results/parsers/QeElectronicParser.hpp"
#include "results/parsers/QeOutputParser.hpp"
#include "results/parsers/QePhononParser.hpp"
#include "results/parsers/XsfVolumetricReader.hpp"
#include "results/parsers/VaspDoscarParser.hpp"
#include "results/parsers/VaspEigenvalParser.hpp"
#include "results/parsers/VaspOszicarParser.hpp"
#include "results/parsers/VaspOutcarParser.hpp"
#include "results/parsers/VaspProcarParser.hpp"
#include "results/parsers/VaspVolumetricReader.hpp"
#include "results/parsers/VasprunParser.hpp"

#include <algorithm>
#include <cctype>
#include <string>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string lowerExtension(const std::filesystem::path &path) {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return ext;
}

[[nodiscard]] std::string upperFilename(const std::filesystem::path &path) {
  std::string name = path.filename().string();
  std::ranges::transform(name, name.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::toupper(chr)); });
  return name;
}

[[nodiscard]] int filePriority(const std::filesystem::path &path) {
  const std::string ext = lowerExtension(path);
  const std::string fname = upperFilename(path);
  if (ext == ".castep" || fname == "VASPRUN.XML" || fname == "DATA-FILE-SCHEMA.XML" ||
      ext == ".pwo" || ext == ".outmol") {
    return 0;
  }
  if (fname == "OUTCAR" || fname.ends_with(".OUTCAR") || ext == ".geom") {
    return 1;
  }
  if (fname == "OSZICAR" || fname.ends_with(".OSZICAR") || ext == ".bands") {
    return 2;
  }
  if (fname == "DOSCAR" || fname.ends_with(".DOSCAR") || ext == ".pdos_weights" ||
      ext == ".pdos_bin") {
    return 3;
  }
  if (fname == "PROCAR" || fname.ends_with(".PROCAR") || ext == ".phonon" || ext == ".phonon_dos") {
    return 4;
  }
  return 5;
}

} // namespace

ResultParserFactory::ResultParserFactory() {
  registerParser(std::make_unique<CastepOutputParser>());
  registerParser(std::make_unique<CastepBandsParser>());
  registerParser(std::make_unique<CastepPdosParser>());
  registerParser(std::make_unique<CastepPdosBinParser>());
  registerParser(std::make_unique<CastepElnesBinParser>());
  registerParser(std::make_unique<CastepOmeBinParser>());
  registerParser(std::make_unique<CastepPhononParser>());
  registerParser(std::make_unique<CastepDensityReader>());
  registerParser(std::make_unique<CastepGeomParser>());
  registerParser(std::make_unique<CastepMagresParser>());
  registerParser(std::make_unique<CubeVolumetricReader>());
  registerParser(std::make_unique<LammpsLogParser>());
  registerParser(std::make_unique<LammpsFixAveParser>());
  registerParser(std::make_unique<QeOutputParser>());
  registerParser(std::make_unique<QeBandsParser>());
  registerParser(std::make_unique<QeDosParser>());
  registerParser(std::make_unique<QePhononParser>());
  registerParser(std::make_unique<XsfVolumetricReader>());
  registerParser(std::make_unique<DmolOutputParser>());
  registerParser(std::make_unique<DmolDosParser>());
  registerParser(std::make_unique<DmolBandParser>());
  registerParser(std::make_unique<DmolGrdReader>());
  registerParser(std::make_unique<VasprunParser>());
  registerParser(std::make_unique<VaspOutcarParser>());
  registerParser(std::make_unique<VaspOszicarParser>());
  registerParser(std::make_unique<VaspDoscarParser>());
  registerParser(std::make_unique<VaspEigenvalParser>());
  registerParser(std::make_unique<VaspProcarParser>());
  registerParser(std::make_unique<VaspVolumetricReader>());
}

ResultParserFactory &ResultParserFactory::instance() {
  static ResultParserFactory factory;
  return factory;
}

void ResultParserFactory::registerParser(std::unique_ptr<IResultParser> parser) {
  if (!parser) {
    return;
  }
  const bool exists = std::ranges::any_of(
      parsers_, [&](const auto &existing) { return existing->name() == parser->name(); });
  if (!exists) {
    parsers_.push_back(std::move(parser));
  }
}

const IResultParser *
ResultParserFactory::findParser(const std::filesystem::path &path) const noexcept {
  for (const auto &parser : parsers_) {
    if (parser->canParse(path)) {
      return parser.get();
    }
  }
  return nullptr;
}

std::expected<CalculationResult, std::string>
ResultParserFactory::parseFile(const std::filesystem::path &path,
                               const ParseOptions &options) const {
  if (!std::filesystem::exists(path)) {
    return std::unexpected("ResultParserFactory::parseFile: file does not exist: " + path.string());
  }
  const IResultParser *parser = findParser(path);
  if (parser == nullptr) {
    return std::unexpected("ResultParserFactory::parseFile: no parser registered for " +
                           path.string());
  }
  return parser->parse(path, options);
}

std::expected<CalculationResult, std::string>
ResultParserFactory::parseDirectory(const std::filesystem::path &dir, std::string_view seed,
                                    const ParseOptions &options) const {
  if (!std::filesystem::is_directory(dir)) {
    return std::unexpected("ResultParserFactory::parseDirectory: not a directory: " + dir.string());
  }

  std::vector<std::filesystem::path> candidates;
  for (const auto &entry : std::filesystem::directory_iterator(dir)) {
    if (!entry.is_regular_file()) {
      continue;
    }
    const auto &entry_path = entry.path();
    if (!seed.empty() && entry_path.stem().string() != seed) {
      continue;
    }
    if (findParser(entry_path) != nullptr) {
      candidates.push_back(entry_path);
    }
  }

  if (candidates.empty()) {
    return std::unexpected("ResultParserFactory::parseDirectory: no supported output files found.");
  }

  std::ranges::sort(candidates, [](const auto &lhs, const auto &rhs) {
    const int prio_lhs = filePriority(lhs);
    const int prio_rhs = filePriority(rhs);
    if (prio_lhs != prio_rhs) {
      return prio_lhs < prio_rhs;
    }
    return lhs.filename().string() < rhs.filename().string();
  });

  CalculationResult merged;
  merged.source_path = dir.string();
  for (const auto &file : candidates) {
    const IResultParser *parser = findParser(file);
    if (parser == nullptr) {
      continue;
    }
    if (merged.origin == CodeOrigin::Unknown) {
      merged.origin = parser->origin();
    }
    auto status = parser->parseInto(file, merged, options);
    if (!status) {
      return std::unexpected("Failed parsing " + file.filename().string() + ": " + status.error());
    }
  }

  return merged;
}

} // namespace correlation::results::parsers
