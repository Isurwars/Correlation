// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only

#include "fuzz_utils.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <cstddef>
#include <cstdint>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  if (size == 0U || size > (1U << 18U)) {
    return 0;
  }

  const correlation::fuzz::FuzzFile castep_file(".castep");
  castep_file.write(data, size);
  static_cast<void>(
      correlation::results::parsers::ResultParserFactory::instance().parseFile(castep_file.path()));

  const correlation::fuzz::FuzzFile bands_file(".bands");
  bands_file.write(data, size);
  static_cast<void>(
      correlation::results::parsers::ResultParserFactory::instance().parseFile(bands_file.path()));

  return 0;
}
