/**
 * @file ReaderFactory.cpp
 * @brief Implementation of the reader factory.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "readers/ReaderFactory.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>

namespace correlation::readers {

namespace {

std::string_view sniffFormatFromLine(std::string_view uline) {
  if (uline.contains("ITEM: TIMESTEP") || uline.contains("ITEM: NUMBER OF ATOMS") ||
      uline.contains("ITEM: BOX BOUNDS") || uline.contains("ITEM: ATOMS")) {
    return ".dump";
  }
  if (uline.contains("CELL_PARAMETERS") || uline.contains("ATOMIC_POSITIONS") ||
      uline.contains("QUANTUM ESPRESSO") || uline.contains("PWSCF") || uline.contains("&CONTROL") ||
      uline.contains("&SYSTEM")) {
    return ".pwo";
  }
  if (uline.contains("&CELL") || uline.contains("&COORD") || uline.contains("&GLOBAL") ||
      uline.contains("CP2K")) {
    return ".restart";
  }
  if (uline.contains("O   R   C   A") || uline.contains("ORCA") ||
      uline.contains("CARTESIAN COORDINATES (ANGSTROEM)")) {
    return ".orca";
  }
  if (uline.contains("GPAW") || uline.contains("PROJECTOR-AUGMENTED WAVE")) {
    return ".gpaw";
  }
  if (uline.contains("ABINIT") || uline.contains("RPRIM") || uline.contains("ACELL")) {
    return ".abi";
  }
  if (uline.contains("DFTB+") || uline.contains("GENFORMAT")) {
    return ".gen";
  }
  if (uline.contains("NEQUIP") || uline.contains("NEQUIP_ENERGY")) {
    return ".nequip";
  }
  if (uline.contains("VASP.") || uline.contains("POTCAR:")) {
    return ".outcar";
  }
  return "";
}

std::string sniffFormatFromOutFile(std::string_view filename) {
  std::ifstream file{std::string(filename)};
  if (!file.is_open()) {
    return "";
  }

  std::string line;
  // Read first 200 lines to sniff content
  for (int i = 0; i < 200 && std::getline(file, line); ++i) {
    // Convert to uppercase for matching
    std::string uline = line;
    for (auto &chr : uline) {
      chr = static_cast<char>(std::toupper(static_cast<unsigned char>(chr)));
    }

    const std::string_view format = sniffFormatFromLine(uline);
    if (!format.empty()) {
      return std::string(format);
    }
  }

  return "";
}

bool isLammpsDumpFilenamePattern(std::string_view filename) {
  if (filename.empty()) {
    return false;
  }
  std::string basename = std::filesystem::path(filename).filename().string();
  std::ranges::transform(basename, basename.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return basename.starts_with("dump.") || basename.contains(".dump.") ||
         basename.contains(".lammpstrj.");
}

} // namespace

ReaderFactory &ReaderFactory::instance() {
  static ReaderFactory instance_val;
  return instance_val;
}

bool ReaderFactory::registerReader(std::unique_ptr<BaseReader> reader) {
  if (!reader) {
    return false;
  }

  for (const auto &ext : reader->getExtensions()) {
    std::string lower_ext = ext;
    if (lower_ext.empty()) {
      continue;
    }
    if (lower_ext[0] != '.') {
      lower_ext.insert(0, 1, '.');
    }
    std::ranges::transform(lower_ext, lower_ext.begin(),
                           [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
    extension_map_[lower_ext] = reader.get();
  }

  readers_.push_back(std::move(reader));
  return true;
}

BaseReader *ReaderFactory::getReaderForExtension(const ReaderExtensionQuery &query) const {
  std::string lower_ext = std::string(query.extension);
  if (lower_ext.empty()) {
    return nullptr;
  }
  if (lower_ext[0] != '.') {
    lower_ext.insert(0, 1, '.');
  }
  std::ranges::transform(lower_ext, lower_ext.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });

  if ((lower_ext == ".out" || lower_ext == ".in") && !query.filename.empty()) {
    const std::string sniffed = sniffFormatFromOutFile(query.filename);
    if (!sniffed.empty()) {
      const auto iter = extension_map_.find(sniffed);
      if (iter != extension_map_.end()) {
        return iter->second;
      }
    }
  }

  const auto iter = extension_map_.find(lower_ext);
  if (iter != extension_map_.end()) {
    return iter->second;
  }

  if (!query.filename.empty()) {
    if (isLammpsDumpFilenamePattern(query.filename)) {
      const auto dump_iter = extension_map_.find(".dump");
      if (dump_iter != extension_map_.end()) {
        return dump_iter->second;
      }
    }
    const std::string sniffed = sniffFormatFromOutFile(query.filename);
    if (!sniffed.empty()) {
      const auto sniff_iter = extension_map_.find(sniffed);
      if (sniff_iter != extension_map_.end()) {
        return sniff_iter->second;
      }
    }
  }
  return nullptr;
}

BaseReader *ReaderFactory::getReaderForExtension(std::string_view extension) const {
  return getReaderForExtension(ReaderExtensionQuery{.extension = extension, .filename = {}});
}

std::vector<std::string> ReaderFactory::getAllExtensions() const {
  std::vector<std::string> extensions;
  extensions.reserve(extension_map_.size());
  for (const auto &[ext, unused] : extension_map_) {
    extensions.push_back(ext);
  }
  return extensions;
}

const std::vector<std::unique_ptr<BaseReader>> &ReaderFactory::getReaders() const {
  return readers_;
}

} // namespace correlation::readers
