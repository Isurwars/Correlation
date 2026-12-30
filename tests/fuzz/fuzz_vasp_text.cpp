/**
 * @file fuzz_vasp_text.cpp
 * @brief LibFuzzer target dispatching to VASP OUTCAR, OSZICAR, DOSCAR, and PROCAR parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspDoscarParser.hpp"
#include "results/parsers/VaspOszicarParser.hpp"
#include "results/parsers/VaspOutcarParser.hpp"
#include "results/parsers/VaspProcarParser.hpp"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  if (size < 2U) {
    return 0;
  }
  const uint8_t selector = data[0] % 4U;
  const auto tmp = std::filesystem::temp_directory_path() / "corr_fuzz_vasp_text.tmp";
  {
    std::ofstream ofs(tmp, std::ios::binary);
    ofs.write(reinterpret_cast<const char *>(data + 1U), static_cast<std::streamsize>(size - 1U));
  }

  correlation::results::CalculationResult result;
  std::expected<void, std::string> status;
  if (selector == 0U) {
    status = correlation::results::parsers::VaspOutcarParser{}.parseInto(tmp, result);
  } else if (selector == 1U) {
    status = correlation::results::parsers::VaspOszicarParser{}.parseInto(tmp, result);
  } else if (selector == 2U) {
    status = correlation::results::parsers::VaspDoscarParser{}.parseInto(tmp, result);
  } else {
    status = correlation::results::parsers::VaspProcarParser{}.parseInto(tmp, result);
  }
  std::error_code err_code;
  std::filesystem::remove(tmp, err_code);
  static volatile bool sink = false;
  sink = status.has_value();
  return 0;
}
