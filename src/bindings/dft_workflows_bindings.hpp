/**
 * @file dft_workflows_bindings.hpp
 * @brief pybind11 bindings for unified 4-code DFT decks, workspaces, workflow DAGs,
 *        advanced builders, thermochemistry, and NEB barrier analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <pybind11/pybind11.h>

void init_dft_workflows(pybind11::module_ &mod);
