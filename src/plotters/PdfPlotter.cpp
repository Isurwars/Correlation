/**
 * @file PdfPlotter.cpp
 * @brief Shared PDF drawing primitives, color blending, and ASCII text formatting helpers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "plotters/pdf/PdfInternalHelpers.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <string>

namespace correlation::plotters::pdf_detail {

// Blend foreground color with background color using a given opacity to simulate transparency
[[nodiscard]] uint32_t blendColor(BlendParams colors, real_t opacity) {
  auto const r_fg = static_cast<real_t>((colors.fg >> 16U) & 0xffU);
  auto const g_fg = static_cast<real_t>((colors.fg >> 8U) & 0xffU);
  auto const b_fg = static_cast<real_t>(colors.fg & 0xffU);

  auto const r_bg = static_cast<real_t>((colors.bg >> 16U) & 0xffU);
  auto const g_bg = static_cast<real_t>((colors.bg >> 8U) & 0xffU);
  auto const b_bg = static_cast<real_t>(colors.bg & 0xffU);

  auto const red =
      static_cast<uint32_t>(r_fg * opacity + r_bg * (static_cast<real_t>(1.0) - opacity));
  auto const green =
      static_cast<uint32_t>(g_fg * opacity + g_bg * (static_cast<real_t>(1.0) - opacity));
  auto const blue =
      static_cast<uint32_t>(b_fg * opacity + b_bg * (static_cast<real_t>(1.0) - opacity));

  return pdfRgb(red, green, blue);
}

// Format numbers in standard ASCII scientific notation for PDF compatibility
[[nodiscard]] std::string fmtScientificPdf(real_t value) {
  real_t const abs_value = std::abs(value);
  if (abs_value < static_cast<real_t>(1e-12)) {
    return "0";
  }

  if (abs_value < static_cast<real_t>(0.01) || abs_value >= static_cast<real_t>(10000.0)) {
    auto const exponent = static_cast<int>(std::floor(std::log10(abs_value)));
    real_t const fraction =
        value / std::pow(static_cast<real_t>(10.0), static_cast<real_t>(exponent));
    return std::format("{:.1f}x10^{}", fraction, exponent);
  }

  std::string str = std::format("{:.2f}", value);
  auto const dot = str.find('.');
  if (dot != std::string::npos) {
    std::size_t const last = str.find_last_not_of('0');
    if (last != std::string::npos && last > dot) {
      str = str.substr(0, last + 1);
    } else if (last == dot) {
      str = str.substr(0, dot);
    }
  }
  return str;
}

// Sanitize unit strings to use ASCII superscripts instead of Unicode
[[nodiscard]] std::string sanitizeUnitPdf(const std::string &unit) {
  std::string clean = unit;
  auto const replace_all = [](std::string &str, const std::string &search_for,
                              const std::string &replacement) {
    size_t start_pos = 0;
    while ((start_pos = str.find(search_for, start_pos)) != std::string::npos) {
      str.replace(start_pos, search_for.length(), replacement);
      start_pos += replacement.length();
    }
  };
  replace_all(clean, "⁻¹", "^-1");
  replace_all(clean, "⁻", "^-");
  replace_all(clean, "⁰", "^0");
  replace_all(clean, "¹", "^1");
  replace_all(clean, "²", "^2");
  replace_all(clean, "³", "^3");
  replace_all(clean, "⁴", "^4");
  replace_all(clean, "⁵", "^5");
  replace_all(clean, "⁶", "^6");
  replace_all(clean, "⁷", "^7");
  replace_all(clean, "⁸", "^8");
  replace_all(clean, "⁹", "^9");
  replace_all(clean, "×", "x");
  return clean;
}

// Helper to draw text with specified alignment (TextAnchor) and optional rotation angle
void drawPdfText(pdf_doc *pdf, struct pdf_object *page, const std::string &text, PdfPoint pos,
                 real_t size, TextAnchor anchor, uint32_t color, real_t angle) {
  std::string const sanitized = sanitizeUnitPdf(text);
  float width = 0.0F;
  pdf_get_font_text_width(pdf, "Helvetica", sanitized.c_str(), static_cast<float>(size), &width);

  auto offset_factor = static_cast<real_t>(0.0);
  if (anchor == TextAnchor::Middle) {
    offset_factor = static_cast<real_t>(0.5);
  } else if (anchor == TextAnchor::End) {
    offset_factor = static_cast<real_t>(1.0);
  }

  real_t const offset_x = -offset_factor * static_cast<real_t>(width) * std::cos(angle);
  real_t const offset_y = -offset_factor * static_cast<real_t>(width) * std::sin(angle);
  real_t const x_aligned = pos.x + offset_x;
  real_t const y_aligned = pos.y + offset_y;

  if (angle != static_cast<real_t>(0.0)) {
    pdf_add_text_rotate(pdf, page, sanitized.c_str(), static_cast<float>(size),
                        static_cast<float>(x_aligned), static_cast<float>(y_aligned),
                        static_cast<float>(angle), color);
  } else {
    pdf_add_text(pdf, page, sanitized.c_str(), static_cast<float>(size),
                 static_cast<float>(x_aligned), static_cast<float>(y_aligned), color);
  }
}

} // namespace correlation::plotters::pdf_detail
