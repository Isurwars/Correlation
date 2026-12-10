/**
 * @file PdfInternalHelpers.hpp
 * @brief Shared PDF drawing constants, color blending, formatting, and text helpers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "math/Precision.hpp"
#include "plotters/PlotTypes.hpp"
#include "plotters/pdfgen.h"

#include <charconv>
#include <cstdint>
#include <numbers>
#include <string>
#include <string_view>

namespace correlation::plotters::pdf_detail {

// Constants
constexpr real_t PI = std::numbers::pi_v<real_t>;
constexpr uint32_t PDF_TRANSPARENT_COLOR = 0xff000000U;
constexpr uint32_t PDF_COLOR_BLACK = 0x00000000U;

[[nodiscard]] constexpr uint32_t pdfRgb(uint32_t red, uint32_t green, uint32_t blue) noexcept {
  return ((red & 0xffU) << 16U) | ((green & 0xffU) << 8U) | (blue & 0xffU);
}

// Extract color from string "#RRGGBB"
[[nodiscard]] inline uint32_t parseHexColor(std::string_view hex) {
  if (hex.length() == 7 && hex[0] == '#') {
    unsigned int red = 0;
    unsigned int green = 0;
    unsigned int blue = 0;
    std::from_chars(hex.data() + 1, hex.data() + 3, red, 16);
    std::from_chars(hex.data() + 3, hex.data() + 5, green, 16);
    std::from_chars(hex.data() + 5, hex.data() + 7, blue, 16);
    return pdfRgb(red, green, blue);
  }
  return PDF_COLOR_BLACK;
}

struct BlendParams {
  uint32_t fg;
  uint32_t bg;
};

[[nodiscard]] uint32_t blendColor(BlendParams colors, real_t opacity);
[[nodiscard]] std::string fmtScientificPdf(real_t value);
[[nodiscard]] std::string sanitizeUnitPdf(const std::string &unit);

struct PdfPoint {
  real_t x;
  real_t y;
};

void drawPdfText(pdf_doc *pdf, struct pdf_object *page, const std::string &text, PdfPoint pos,
                 real_t size, TextAnchor anchor, uint32_t color,
                 real_t angle = static_cast<real_t>(0.0));

} // namespace correlation::plotters::pdf_detail
