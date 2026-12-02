#include "fuzz_cell_builder.hpp"

#include "analysis/DistributionFunctions.hpp"
#include "calculators/spatial/ClusterCalculator.hpp"

#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <print>

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t *data, std::size_t size) {
  try {
    auto input = correlation::fuzz::buildBoundedFuzzInput(data, size);
    correlation::analysis::DistributionFunctions dists(std::move(input.cell), input.cutoff,
                                                       std::move(input.cutoffs));
    const correlation::calculators::ClusterCalculator calc;
    calc.calculateFrame(dists, input.settings);
  } catch (const std::exception &err) {
    if (std::getenv("FUZZ_VERBOSE") != nullptr) {
      std::println(stderr, "Cluster fuzz rejected input: {}", err.what());
    }
  }
  return 0;
}
