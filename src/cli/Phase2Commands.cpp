/**
 * @file Phase2Commands.cpp
 * @brief Implementation of `volumetric-diff`, `bader`, and `pipeline` CLI subcommands.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/Phase2Commands.hpp"

#include "calculators/volumetric/BaderAnalyzer.hpp"
#include "calculators/volumetric/PlanarAverageCalculator.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineSerializer.hpp"
#include "readers/FileReader.hpp"
#include "results/parsers/ResultParserFactory.hpp"
#include "writers/CubeWriter.hpp"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace correlation::cli {

namespace {

void writeDataTableCsv(const pipeline::DataTable &table, const std::filesystem::path &csv_path) {
  std::ofstream out(csv_path, std::ios::binary | std::ios::trunc);
  if (!out.is_open() || table.column_names.empty()) {
    return;
  }
  for (std::size_t col = 0U; col < table.column_names.size(); ++col) {
    if (col > 0U) {
      out << ",";
    }
    out << table.column_names[col];
  }
  out << "\n" << std::setprecision(10);

  const std::size_t nrows = table.rowCount();
  for (std::size_t row = 0U; row < nrows; ++row) {
    for (std::size_t col = 0U; col < table.column_names.size(); ++col) {
      if (col > 0U) {
        out << ",";
      }
      const auto iter = table.columns.find(table.column_names[col]);
      if (iter != table.columns.end() && row < iter->second.size()) {
        out << iter->second[row];
      }
    }
    out << "\n";
  }
}

void writeBaderCsv(const calculators::volumetric::BaderResult &res,
                   const std::filesystem::path &csv_path) {
  std::ofstream out(csv_path, std::ios::binary | std::ios::trunc);
  if (!out.is_open()) {
    return;
  }
  out << "atom_index,element,charge,volume_a3,voxel_count,max_density\n"
      << std::fixed << std::setprecision(6);
  for (const auto &atom : res.atoms) {
    out << atom.atom_index << "," << atom.element << "," << atom.charge << "," << atom.volume_a3
        << "," << atom.voxel_count << "," << atom.max_density << "\n";
  }
}

} // namespace

int executeVolumetricDiff(const VolumetricDiffOptions &opts) {
  try {
    if (opts.total_file.empty() || opts.sub_files.empty()) {
      std::cerr << "Error: volumetric-diff requires a total grid and at least one subsystem grid\n";
      return 1;
    }
    const auto &factory = results::parsers::ResultParserFactory::instance();
    const auto total_res = factory.parseFile(opts.total_file);
    if (!total_res || total_res->grids.empty()) {
      std::cerr << "Error: failed reading total grid from '" << opts.total_file << "'\n";
      return 1;
    }

    std::vector<core::VolumetricGrid> subsystems;
    subsystems.reserve(opts.sub_files.size());
    for (const auto &sub_path : opts.sub_files) {
      const auto sub_res = factory.parseFile(sub_path);
      if (!sub_res || sub_res->grids.empty()) {
        std::cerr << "Error: failed reading subsystem grid from '" << sub_path << "'\n";
        return 1;
      }
      subsystems.push_back(sub_res->grids.front());
    }

    const auto diff_res = calculators::volumetric::PlanarAverageCalculator::chargeDensityDifference(
        total_res->grids.front(), subsystems);
    if (!diff_res) {
      std::cerr << "Error: " << diff_res.error() << "\n";
      return 1;
    }
    if (const auto write_res = writers::CubeWriter::write(*diff_res, opts.output_cube);
        !write_res) {
      std::cerr << "Error: " << write_res.error() << "\n";
      return 1;
    }
    std::cout << std::fixed << std::setprecision(6) << "Wrote charge-density difference -> "
              << opts.output_cube << " (integrated residual: " << diff_res->integrate() << ")\n";
    return 0;
  } catch (const std::exception &err) {
    std::cerr << "Error: " << err.what() << "\n";
    return 1;
  }
}

int executeBader(const BaderCommandOptions &opts) {
  try {
    const auto &factory = results::parsers::ResultParserFactory::instance();
    const auto parsed = factory.parseFile(opts.input_file);
    if (!parsed || parsed->grids.empty()) {
      std::cerr << "Error: failed reading volumetric grid from '" << opts.input_file << "'\n";
      return 1;
    }

    calculators::volumetric::BaderOptions bader_opts{};
    bader_opts.vacuum_tolerance = opts.vacuum_tolerance;
    const auto res =
        calculators::volumetric::BaderAnalyzer::analyze(parsed->grids.front(), bader_opts);
    if (!res) {
      std::cerr << "Error: " << res.error() << "\n";
      return 1;
    }

    std::cout << std::fixed << std::setprecision(4)
              << "Bader sites:  " << res->atoms.size() << "\n"
              << "Total charge: " << res->total_charge << "\n"
              << "Vacuum charge:" << res->vacuum_charge << "\n"
              << "Total volume: " << res->total_volume_a3 << " A^3\n";

    if (!opts.output_csv.empty()) {
      writeBaderCsv(*res, opts.output_csv);
      std::cout << "Exported per-atom Bader table -> " << opts.output_csv << "\n";
    }
    return 0;
  } catch (const std::exception &err) {
    std::cerr << "Error: " << err.what() << "\n";
    return 1;
  }
}

int executePipeline(const PipelineCommandOptions &opts) {
  try {
    const auto session = pipeline::PipelineSerializer::loadFromFile(opts.session_file);
    if (!session) {
      std::cerr << "Error: " << session.error() << "\n";
      return 1;
    }

    const std::string src_path =
        opts.input_override.empty() ? session->source_path : opts.input_override;
    if (src_path.empty()) {
      std::cerr << "Error: pipeline session has no source_path; pass --input <file>\n";
      return 1;
    }

    pipeline::PipelineEngine engine;
    for (const auto &mod : session->modifiers) {
      engine.append(mod);
    }

    const auto traj = readers::readTrajectory(src_path, readers::FileType::Unknown);
    const std::size_t frame =
        opts.frame_index < traj.getFrameCount() ? opts.frame_index : session->frame_index;
    const auto state = engine.evaluateFrame(traj, frame);

    std::cout << "Evaluated " << engine.modifierCount() << " modifier(s) on frame " << frame
              << " (" << state.cell().atomCount() << " atoms, " << state.tables().size()
              << " table(s))\n";

    if (!opts.output_dir.empty()) {
      std::filesystem::create_directories(opts.output_dir);
      for (const auto &[name, table] : state.tables()) {
        const auto csv_path = std::filesystem::path(opts.output_dir) / (name + ".csv");
        writeDataTableCsv(table, csv_path);
        std::cout << "  Exported table '" << name << "' -> " << csv_path.string() << "\n";
      }
    }
    return 0;
  } catch (const std::exception &err) {
    std::cerr << "Error: " << err.what() << "\n";
    return 1;
  }
}

} // namespace correlation::cli
