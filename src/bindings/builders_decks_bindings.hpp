/**
 * @file builders_decks_bindings.hpp
 * @brief Pybind11 registration for structure builders and CASTEP/LAMMPS input deck generators.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <pybind11/pybind11.h>

void init_builders_decks(const pybind11::module_ &mod);
