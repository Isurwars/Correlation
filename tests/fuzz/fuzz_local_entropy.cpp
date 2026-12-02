#include "fuzz_cell_builder.hpp"

#include "analysis/DistributionFunctions.hpp"
#include "calculators/order/LocalEntropyCalculator.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <print>

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t *data, std::size_t size) {
  try {
    auto input = correlation::fuzz::buildBoundedFuzzInput(data, size);
    correlation::analysis::DistributionFunctions dists(std::move(input.cell), input.settings.r_max,
                                                       std::move(input.cutoffs));
    const correlation::calculators::LocalEntropyCalculator calc;
    calc.calculateFrame(dists, input.settings);
  } catch (const std::exception &err) {
    if (std::getenv("FUZZ_VERBOSE") != nullptr) {
      std::println(stderr, "LocalEntropy fuzz rejected input: {}", err.what());
    }
  }
  return 0;
}
