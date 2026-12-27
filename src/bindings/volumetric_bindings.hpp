/**
 * @file volumetric_bindings.hpp
 * @brief pybind11 registration header for volumetric analysis tools.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <pybind11/pybind11.h>

void init_volumetric(const pybind11::module_ &mod);
