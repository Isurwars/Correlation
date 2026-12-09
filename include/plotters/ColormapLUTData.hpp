/**
 * @file ColormapLUTData.hpp
 * @brief External declarations for 256-entry perceptual colormap lookup tables.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "plotters/ColormapService.hpp"

#include <array>

namespace correlation::plotters::colormap_detail {

extern const std::array<RgbaColor, 256> VIRIDIS_LUT;
extern const std::array<RgbaColor, 256> PLASMA_LUT;
extern const std::array<RgbaColor, 256> COOLWARM_LUT;
extern const std::array<RgbaColor, 256> TURBO_LUT;

} // namespace correlation::plotters::colormap_detail
