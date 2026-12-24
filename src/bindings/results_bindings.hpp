/**
 * @file results_bindings.hpp
 * @brief Pybind11 registration for CalculationResult and ResultParserFactory.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <pybind11/pybind11.h>

void init_results(pybind11::module_ &mod);
