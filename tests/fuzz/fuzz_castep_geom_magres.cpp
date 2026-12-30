/**
 * @file fuzz_castep_geom_magres.cpp
 * @brief LibFuzzer target dispatching to CASTEP .geom, .magres, and Gaussian .cube parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepGeomParser.hpp"
#include "results/parsers/CastepMagresParser.hpp"
#include "results/parsers/CubeVolumetricReader.hpp"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  if (size < 2U) {
    return 0;
  }
  const uint8_t selector = data[0] % 3U;
  const auto tmp = std::filesystem::temp_directory_path() / "corr_fuzz_geom_magres.tmp";
  {
    std::ofstream ofs(tmp, std::ios::binary);
    ofs.write(reinterpret_cast<const char *>(data + 1U), static_cast<std::streamsize>(size - 1U));
  }

  correlation::results::CalculationResult result;
  std::expected<void, std::string> status;
  if (selector == 0U) {
    status = correlation::results::parsers::CastepGeomParser{}.parseInto(tmp, result);
  } else if (selector == 1U) {
    status = correlation::results::parsers::CastepMagresParser{}.parseInto(tmp, result);
  } else {
    status = correlation::results::parsers::CubeVolumetricReader{}.parseInto(tmp, result);
  }
  std::error_code err_code;
  std::filesystem::remove(tmp, err_code);
  static volatile bool sink = false;
  sink = status.has_value();
  return 0;
}
