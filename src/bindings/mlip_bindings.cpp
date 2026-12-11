/**
 * @file mlip_bindings.cpp
 * @brief Entry point registering MLIP, graph, TDOS, and Eliashberg Python bindings.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "mlip_bindings.hpp"
#include "mlip_bindings_internal.hpp"

void init_mlip(py::module_ &mod) {
  using namespace correlation::bindings::mlip_detail;
  bindPeriodicGraphData(mod);
  bindPeriodicGraphBuilder(mod);
  bindMlipOutput(mod);
  bindSpinChargeCalculators(mod);
  bindMlipInterface(mod);
  bindTdos(mod);
  bindEliashberg(mod);
  bindFrozenPhonon(mod);
  bindGraphDescriptors(mod);
}
