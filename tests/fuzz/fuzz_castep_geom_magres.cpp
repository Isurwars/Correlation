/**
 * @file fuzz_castep_geom_magres.cpp
 * @brief LibFuzzer target dispatching to CASTEP .geom, .magres, and Gaussian .cube parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "fuzz_utils.hpp"
#include "results/parsers/CastepGeomParser.hpp"
#include "results/parsers/CastepMagresParser.hpp"
#include "results/parsers/CubeVolumetricReader.hpp"

#include <cstdint>
#include <string>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  constexpr size_t MAX_FUZZ_BYTES = 1024U * 1024U;
  if (size < 2U || size > MAX_FUZZ_BYTES) {
    return 0;
  }
  const uint8_t selector = data[0] % 3U;
  const FuzzFile tmp(data + 1U, size - 1U, ".castep");

  correlation::results::CalculationResult result;
  std::expected<void, std::string> status;
  if (selector == 0U) {
    status = correlation::results::parsers::CastepGeomParser{}.parseInto(tmp.path(), result);
  } else if (selector == 1U) {
    status = correlation::results::parsers::CastepMagresParser{}.parseInto(tmp.path(), result);
  } else {
    status = correlation::results::parsers::CubeVolumetricReader{}.parseInto(tmp.path(), result);
  }
  static volatile bool sink = false;
  sink = status.has_value();
  return 0;
}
