/**
 * @file electronic_phonon_bindings.hpp
 * @brief Pybind11 registration for Phase 3 electronic and phonon analyzers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <pybind11/pybind11.h>

void init_electronic_phonon(const pybind11::module_ &mod);
