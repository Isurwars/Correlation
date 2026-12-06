// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file fuzz_cell_builder.hpp
 * @brief Bounded Cell and AnalysisSettings generator from raw libFuzzer byte streams.
 */
#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Precision.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <tbb/global_control.h>

// Pin oneTBB to a single thread before libFuzzer begins leak tracking so lazy TBB worker-pool
// arenas/TLS blocks cannot trigger in-process LSAN false positives (exit code 77) or oversubscribe
// CPUs under parallel `ctest -L fuzz -j$(nproc)`.
extern "C" inline int LLVMFuzzerInitialize(int * /*argc*/, char *** /*argv*/) {
  static const tbb::global_control fuzz_tbb_serial(
      tbb::global_control::max_allowed_parallelism, 1);
  return 0;
}

namespace correlation::fuzz {

class ByteReader {
public:
  ByteReader(const std::uint8_t *data, std::size_t size) noexcept : data_(data), size_(size) {}

  [[nodiscard]] bool has(std::size_t bytes) const noexcept { return pos_ + bytes <= size_; }

  std::uint8_t nextU8(std::uint8_t fallback = 0) noexcept {
    if (!has(1)) {
      return fallback;
    }
    return data_[pos_++];
  }

  double nextUnit(double fallback = 0.5) noexcept {
    if (!has(2)) {
      return fallback;
    }
    const auto raw = static_cast<std::uint16_t>(static_cast<unsigned>(data_[pos_]) |
                                                (static_cast<unsigned>(data_[pos_ + 1]) << 8U));
    pos_ += 2;
    return static_cast<double>(raw) / 65535.0;
  }

  double nextRange(double min_val, double max_val) noexcept {
    return min_val + (max_val - min_val) * nextUnit();
  }

private:
  const std::uint8_t *data_;
  std::size_t size_;
  std::size_t pos_ = 0;
};

struct FuzzInput {
  correlation::core::Cell cell;
  correlation::analysis::AnalysisSettings settings;
  correlation::analysis::BondCutoffMatrix cutoffs;
  correlation::real_t cutoff{static_cast<correlation::real_t>(3.0)};
};

inline FuzzInput buildBoundedFuzzInput(const std::uint8_t *data, std::size_t size) {
  ByteReader reader(data, size);
  const double len_x = reader.nextRange(4.0, 20.0);
  const double len_y = reader.nextRange(4.0, 20.0);
  const double len_z = reader.nextRange(4.0, 20.0);
  const double alpha = reader.nextRange(65.0, 115.0);
  const double beta = reader.nextRange(65.0, 115.0);
  const double gamma = reader.nextRange(65.0, 115.0);

  correlation::core::Cell cell(
      {static_cast<correlation::real_t>(len_x), static_cast<correlation::real_t>(len_y),
       static_cast<correlation::real_t>(len_z), static_cast<correlation::real_t>(alpha),
       static_cast<correlation::real_t>(beta), static_cast<correlation::real_t>(gamma)});

  constexpr std::array<const char *, 4> SPECIES = {"Si", "O", "Cu", "Fe"};
  const std::size_t n_atoms = 1U + (static_cast<std::size_t>(reader.nextU8()) % 48U);
  for (std::size_t idx = 0; idx < n_atoms; ++idx) {
    const char *sym = SPECIES.at(reader.nextU8() % SPECIES.size());
    const auto pos_x = static_cast<correlation::real_t>(reader.nextRange(-2.0, len_x + 2.0));
    const auto pos_y = static_cast<correlation::real_t>(reader.nextRange(-2.0, len_y + 2.0));
    const auto pos_z = static_cast<correlation::real_t>(reader.nextRange(-2.0, len_z + 2.0));
    cell.addAtom(sym, {pos_x, pos_y, pos_z});
  }
  cell.wrapPositions();

  correlation::analysis::AnalysisSettings settings;
  settings.r_max = static_cast<correlation::real_t>(reader.nextRange(0.5, 8.0));
  settings.r_bin_width = static_cast<correlation::real_t>(reader.nextRange(0.05, 0.8));
  settings.angle_bin_width = static_cast<correlation::real_t>(reader.nextRange(1.0, 15.0));
  settings.q_max = static_cast<correlation::real_t>(reader.nextRange(0.5, 8.0));
  settings.q_bin_width = static_cast<correlation::real_t>(reader.nextRange(0.05, 0.8));
  settings.r_int_max = settings.r_max;

  const auto cutoff = static_cast<correlation::real_t>(reader.nextRange(0.5, 5.0));
  correlation::core::Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();

  return FuzzInput{
      .cell = std::move(cell),
      .settings = settings,
      .cutoffs = traj.getBondCutoffsSQ(),
      .cutoff = cutoff,
  };
}

} // namespace correlation::fuzz
