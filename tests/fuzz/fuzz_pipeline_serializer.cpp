// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only

#include "pipeline/PipelineSerializer.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <string>

extern "C" int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  if (size == 0U || size > (1U << 16U)) {
    return 0;
  }

  const std::string payload(std::bit_cast<const char *>(data), size);
  static_cast<void>(correlation::pipeline::PipelineSerializer::fromJson(payload));
  return 0;
}
