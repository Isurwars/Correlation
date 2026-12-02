/**
 * @file fuzz_chgnet.cpp
 * @brief libFuzzer harness for ChgnetReader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "fuzz_utils.hpp"
#include "readers/ChgnetReader.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <print>

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t *data, std::size_t size) {
  if (size > static_cast<std::size_t>(1U * 1024U * 1024U)) {
    return 0;
  }

  static thread_local correlation::fuzz::FuzzFile fuzz_file(".chgnet");
  fuzz_file.write(data, size);

  try {
    correlation::readers::ChgnetReader reader;
    static_cast<void>(reader.readStructure(fuzz_file.path()));
  } catch (const std::exception &err) {
    if (std::getenv("FUZZ_VERBOSE") != nullptr) {
      std::println(stderr, "ChgnetReader structure error: {}", err.what());
    }
  }

  try {
    correlation::readers::ChgnetReader reader;
    static_cast<void>(reader.readTrajectory(fuzz_file.path()));
  } catch (const std::exception &err) {
    if (std::getenv("FUZZ_VERBOSE") != nullptr) {
      std::println(stderr, "ChgnetReader trajectory error: {}", err.what());
    }
  }

  return 0;
}
