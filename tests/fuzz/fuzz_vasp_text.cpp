/**
 * @file fuzz_vasp_text.cpp
 * @brief LibFuzzer target dispatching to VASP OUTCAR, OSZICAR, DOSCAR, and PROCAR parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "fuzz_utils.hpp"
#include "results/parsers/VaspDoscarParser.hpp"
#include "results/parsers/VaspOszicarParser.hpp"
#include "results/parsers/VaspOutcarParser.hpp"
#include "results/parsers/VaspProcarParser.hpp"

#include <cstdint>
#include <string>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  constexpr size_t MAX_FUZZ_BYTES = 1024U * 1024U;
  if (size < 2U || size > MAX_FUZZ_BYTES) {
    return 0;
  }
  const uint8_t selector = data[0] % 4U;
  const FuzzFile tmp(data + 1U, size - 1U, ".vasp");

  correlation::results::CalculationResult result;
  std::expected<void, std::string> status;
  if (selector == 0U) {
    status = correlation::results::parsers::VaspOutcarParser{}.parseInto(tmp.path(), result);
  } else if (selector == 1U) {
    status = correlation::results::parsers::VaspOszicarParser{}.parseInto(tmp.path(), result);
  } else if (selector == 2U) {
    status = correlation::results::parsers::VaspDoscarParser{}.parseInto(tmp.path(), result);
  } else {
    status = correlation::results::parsers::VaspProcarParser{}.parseInto(tmp.path(), result);
  }
  static volatile bool sink = false;
  sink = status.has_value();
  return 0;
}
