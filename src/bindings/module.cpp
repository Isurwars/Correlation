/**
 * @file module.cpp
 * @brief Root pybind11 module definition for the `correlation` Python package.
 *
 * Registers all sub-layers in dependency order:
 *   1. math        — KernelType enum
 *   2. core        — Atom, Cell, Trajectory
 *   3. io          — file reading (ReaderFactory)
 *   4. analysis    — AnalysisSettings, Histogram, StructureAnalyzer,
 *                    TrajectoryAnalyzer, DistributionFunctions
 *   5. calculators — BaseCalculator, CalculatorFactory
 *   6. writers     — BaseWriter, CSVWriter, WriterFactory, write_csv()
 */

#include "analysis_bindings.hpp"
#include "builders_decks_bindings.hpp"
#include "calculator_bindings.hpp"
#include "core_bindings.hpp"
#include "dft_workflows_bindings.hpp"
#include "electronic_phonon_bindings.hpp"
#include "io_bindings.hpp"
#include "math_bindings.hpp"
#include "mlip_bindings.hpp"
#include "pipeline_bindings.hpp"
#include "results_bindings.hpp"
#include "simulation_bindings.hpp"
#include "symmetry_bindings.hpp"
#include "thermo_bindings.hpp"
#include "volumetric_bindings.hpp"
#include "writer_bindings.hpp"

#include <pybind11/pybind11.h>

PYBIND11_MODULE(_correlation, mod) {
  mod.doc() = "Correlation: Liquid and Amorphous Solid Analysis Tool — Python Bindings\n\n"
              "Quick-start example::\n\n"
              "    import correlation\n\n"
              "    traj = correlation.read('my_sim.lammps')\n"
              "    cell = traj.frames[0]\n\n"
              "    dists = correlation.DistributionFunctions(cell, cutoff=6.0)\n"
              "    dists.calculate_rdf(r_max=15.0, bin_width=0.02)\n"
              "    dists.smooth_all(sigma=0.05)\n\n"
              "    hist = dists.get_histogram('g(r)')\n"
              "    print(hist.bins[:5], hist.partials['Total'][:5])\n\n"
              "    correlation.write_csv('output/sample', dists)\n";

  init_math(mod);
  init_core(mod);
  init_io(mod);
  init_analysis(mod);
  init_calculators(mod);
  init_pipeline(mod);
  init_symmetry(mod);
  init_writers(mod);
  init_mlip(mod);
  init_results(mod);
  init_electronic_phonon(mod);
  init_builders_decks(mod);
  init_volumetric(mod);
  init_thermo(mod);
  init_simulation(mod);
  init_dft_workflows(mod);
}
