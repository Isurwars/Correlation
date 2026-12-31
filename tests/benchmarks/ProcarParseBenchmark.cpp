/**
 * @file ProcarParseBenchmark.cpp
 * @brief Standalone throughput & memory benchmark for streaming VaspProcarParser with and without
 *        parse-time ProjectionFilter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspProcarParser.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using correlation::results::CalculationResult;
  using correlation::results::parsers::ParseOptions;
  using correlation::results::parsers::VaspProcarParser;

  const std::filesystem::path tmp_procar =
      std::filesystem::temp_directory_path() / "correlation_bench_PROCAR";
  constexpr int NK = 64;
  constexpr int NB = 64;
  constexpr int NIONS = 32;

  {
    std::ofstream out(tmp_procar);
    out << "PROCAR lm decomposed\n";
    out << "# of k-points:   " << NK << "         # of bands:   " << NB
        << "         # of ions:   " << NIONS << "\n\n";
    for (int kpt = 1; kpt <= NK; ++kpt) {
      out << " k-point    " << kpt
          << " :    0.00000000 0.00000000 0.00000000     weight = 0.0156\n";
      for (int band = 1; band <= NB; ++band) {
        out << "band   " << band << " # energy   -1.00000000 # occ.  2.00000000\n";
        out << "ion      s     py     pz     px    dxy    dyz    dz2    dxz    dx2    tot\n";
        for (int ion = 1; ion <= NIONS; ++ion) {
          out << "  " << ion << "  0.010 0.010 0.010 0.010 0.005 0.005 0.005 0.005 0.005 0.065\n";
        }
        out << "tot  0.320 0.320 0.320 0.320 0.160 0.160 0.160 0.160 0.160 2.080\n\n";
      }
    }
  }

  const auto file_bytes = std::filesystem::file_size(tmp_procar);
  const double file_mb = static_cast<double>(file_bytes) / (1024.0 * 1024.0);

  const VaspProcarParser parser;
  const auto start_full = std::chrono::steady_clock::now();
  CalculationResult res_full{};
  const auto ok_full = parser.parseInto(tmp_procar, res_full);
  const auto end_full = std::chrono::steady_clock::now();

  ParseOptions filt_opts{};
  filt_opts.projection_filter.ions = {0, 1};
  filt_opts.projection_filter.sum_m = true;
  const auto start_filt = std::chrono::steady_clock::now();
  CalculationResult res_filt{};
  const auto ok_filt = parser.parseInto(tmp_procar, res_filt, filt_opts);
  const auto end_filt = std::chrono::steady_clock::now();

  std::filesystem::remove(tmp_procar);
  if (!ok_full.has_value() || !ok_filt.has_value()) {
    std::cerr << "Benchmark parse failed.\n";
    return 1;
  }

  const double sec_full = std::chrono::duration<double>(end_full - start_full).count();
  const double sec_filt = std::chrono::duration<double>(end_filt - start_filt).count();
  std::cout << std::fixed << std::setprecision(2);
  std::cout << "PROCAR size: " << file_mb << " MB\n";
  std::cout << "Unfiltered:  " << (file_mb / sec_full) << " MB/s ("
            << res_full.projections->memoryBytes() << " B retained)\n";
  std::cout << "Filtered:    " << (file_mb / sec_filt) << " MB/s ("
            << res_filt.projections->memoryBytes() << " B retained)\n";
  return 0;
}
