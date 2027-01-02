/**
 * @file wasm_bindings.cpp
 * @brief Emscripten bindings for running Correlation in the browser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 *
 * Compile with the Emscripten toolchain:
 *   emcmake cmake .. -DBUILD_WASM=ON -DBUILD_TESTING=OFF
 *   cmake --build . --target correlation_wasm
 *
 * Exposes the following to JavaScript via embind:
 *   - Cell, Trajectory, DistributionFunctions (construction + calculation)
 *   - readFromBuffer()  — parse a file buffer into a Trajectory
 *   - Histogram data extraction for plotting
 */

#ifdef __EMSCRIPTEN__

#include "analysis/DistributionFunctions.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "readers/FileReader.hpp"

#include <cstring>
#include <emscripten/bind.h>
#include <emscripten/val.h>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

using namespace emscripten;
using namespace correlation;
using namespace correlation::core;
using namespace correlation::analysis;
using namespace correlation::readers;

// ---------------------------------------------------------------------------
// Helper: write a string buffer to the Emscripten virtual filesystem, read it
// back via the normal reader pipeline. Returns unique_ptr to avoid copy construction
// on move-only Trajectory.
// ---------------------------------------------------------------------------
static std::unique_ptr<Trajectory> readFromBuffer(const std::string &data,
                                                  const std::string &filename) {
  // Write to virtual FS.
  {
    std::ofstream f("/" + filename, std::ios::binary);
    f.write(data.c_str(), static_cast<std::streamsize>(data.size()));
  }
  FileType ft = determineFileType(filename);
  return std::make_unique<Trajectory>(readTrajectory("/" + filename, ft));
}

// ---------------------------------------------------------------------------
// Helper: extract histogram bins as an owned JS Float64Array copy (safe across WASM memory growth).
// ---------------------------------------------------------------------------
static val getBinsJS(const Histogram &h) {
  return val::global("Float64Array").new_(val(typed_memory_view(h.bins.size(), h.bins.data())));
}

// ---------------------------------------------------------------------------
// Helper: extract a partial as an owned JS Float64Array copy.
// ---------------------------------------------------------------------------
static val getPartialJS(const Histogram &h, const std::string &key) {
  auto it = h.partials.find(key);
  if (it == h.partials.end()) {
    return val::null();
  }
  return val::global("Float64Array")
      .new_(val(typed_memory_view(it->second.size(), it->second.data())));
}

// ---------------------------------------------------------------------------
// Helper: list partial keys.
// ---------------------------------------------------------------------------
static val getPartialKeysJS(const Histogram &h) {
  val keys = val::array();
  unsigned idx = 0;
  for (const auto &[k, _] : h.partials) {
    keys.set(idx++, k);
  }
  return keys;
}

// ---------------------------------------------------------------------------
// Factory: create DistributionFunctions from a Trajectory (uses last frame).
// ---------------------------------------------------------------------------
static std::unique_ptr<DistributionFunctions>
createDFFromTrajectory(const Trajectory &traj, real_t cutoff, const val & /*unused_radii*/) {
  if (traj.getFrameCount() == 0) {
    throw std::runtime_error("Trajectory contains no frames");
  }
  Cell frame = traj.getFrame(traj.getFrameCount() - 1);
  return std::make_unique<DistributionFunctions>(frame, cutoff, BondCutoffMatrix{});
}

// ---------------------------------------------------------------------------
// Factory: create DistributionFunctions from a Cell directly.
// ---------------------------------------------------------------------------
static std::unique_ptr<DistributionFunctions> createDFFromCell(const Cell &cell, real_t cutoff) {
  return std::make_unique<DistributionFunctions>(cell, cutoff, BondCutoffMatrix{});
}

// ============================================================================
// Emscripten bindings
// ============================================================================
EMSCRIPTEN_BINDINGS(correlation_wasm) {

  // ---- Vector registrations ----
  register_vector<std::string>("VectorString");
  register_vector<real_t>("VectorReal");

  // ---- Cell ----
  class_<Cell>("Cell")
      .constructor<>()
      .function("atomCount", &Cell::atomCount)
      .function("atom_count", &Cell::atomCount)
      .function("getVolume", &Cell::volume)
      .function("volume", &Cell::volume);

  // ---- Trajectory ----
  class_<Trajectory>("Trajectory")
      .constructor<>()
      .function("numFrames", &Trajectory::getFrameCount)
      .function("num_frames", &Trajectory::getFrameCount)
      .function("getFrameCount", &Trajectory::getFrameCount)
      .function("frame_count", &Trajectory::getFrameCount)
      .function("getFrame", &Trajectory::getFrame)
      .function("get_frame", &Trajectory::getFrame)
      .function("firstFrame", &Trajectory::firstFrame)
      .function("first_frame", &Trajectory::firstFrame)
      .property("timeStep", &Trajectory::getTimeStep, &Trajectory::setTimeStep);

  // ---- Histogram ----
  class_<Histogram>("Histogram")
      .property("title", &Histogram::title)
      .property("xLabel", &Histogram::x_label)
      .property("yLabel", &Histogram::y_label)
      .function("getBins", &getBinsJS)
      .function("get_bins", &getBinsJS)
      .function("getPartial", &getPartialJS)
      .function("get_partial", &getPartialJS)
      .function("getPartialKeys", &getPartialKeysJS)
      .function("get_partial_keys", &getPartialKeysJS);

  // ---- AnalysisSettings ----
  class_<AnalysisSettings>("AnalysisSettings")
      .constructor<>()
      .property("rMax", &AnalysisSettings::r_max)
      .property("rBinWidth", &AnalysisSettings::r_bin_width)
      .property("qMax", &AnalysisSettings::q_max)
      .property("qBinWidth", &AnalysisSettings::q_bin_width)
      .property("angleBinWidth", &AnalysisSettings::angle_bin_width)
      .property("lefCutoff", &AnalysisSettings::lef_cutoff)
      .property("lefSigma", &AnalysisSettings::lef_sigma);

  // ---- DistributionFunctions ----
  class_<DistributionFunctions>("DistributionFunctions")
      .constructor(&createDFFromTrajectory)
      .class_function("fromCell", &createDFFromCell)
      .class_function("from_cell", &createDFFromCell)
      .function("calculateRDF",
                optional_override([](DistributionFunctions &df, real_t r_max, real_t r_bin_width) {
                  df.calculateRDF(RDFParams{.r_max = r_max, .r_bin_width = r_bin_width});
                }))
      .function("calculate_rdf",
                optional_override([](DistributionFunctions &df, real_t r_max, real_t r_bin_width) {
                  df.calculateRDF(RDFParams{.r_max = r_max, .r_bin_width = r_bin_width});
                }))
      .function("calculatePAD", &DistributionFunctions::calculatePAD)
      .function("calculate_pad", &DistributionFunctions::calculatePAD)
      .function("getHistogram", &DistributionFunctions::getHistogram)
      .function("get_histogram", &DistributionFunctions::getHistogram)
      .function("getAvailableHistograms", &DistributionFunctions::getAvailableHistograms)
      .function("get_available_histograms", &DistributionFunctions::getAvailableHistograms);

  // ---- Free functions ----
  function("readFromBuffer", &readFromBuffer);
  function("read_from_buffer", &readFromBuffer);
  function("createDistributionFunctions", &createDFFromTrajectory);
  function("create_distribution_functions", &createDFFromTrajectory);
  function("createDistributionFunctionsFromCell", &createDFFromCell);
  function("create_distribution_functions_from_cell", &createDFFromCell);
}

#endif // __EMSCRIPTEN__
