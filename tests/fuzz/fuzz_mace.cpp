/**
 * @file fuzz_mace.cpp
 * @brief libFuzzer harness for MaceReader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "fuzz_utils.hpp"
#include "readers/MaceReader.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <print>

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t *data, std::size_t size) {
  if (size > static_cast<std::size_t>(1U * 1024U * 1024U)) {
    return 0;
  }

  static thread_local correlation::fuzz::FuzzFile fuzz_file(".mace");
  fuzz_file.write(data, size);

  try {
    correlation::readers::MaceReader reader;
    static_cast<void>(reader.readStructure(fuzz_file.path()));
  } catch (const std::exception &err) {
    if (std::getenv("FUZZ_VERBOSE") != nullptr) {
      std::println(stderr, "MaceReader structure error: {}", err.what());
    }
  }

  try {
    correlation::readers::MaceReader reader;
    static_cast<void>(reader.readTrajectory(fuzz_file.path()));
  } catch (const std::exception &err) {
    if (std::getenv("FUZZ_VERBOSE") != nullptr) {
      std::println(stderr, "MaceReader trajectory error: {}", err.what());
    }
  }

  return 0;
}
