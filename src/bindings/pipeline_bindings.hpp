/**
 * @file pipeline_bindings.hpp
 * @brief Pybind11 registration declaration for correlation::pipeline types.
 */

#pragma once

#include <pybind11/pybind11.h>

void init_pipeline(const pybind11::module_ &mod);
