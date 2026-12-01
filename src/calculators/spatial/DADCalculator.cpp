/**
 * @file DADCalculator.cpp
 * @brief Implementation of the dihedral angle distribution calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/DADCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "math/Constants.hpp"

#include <span>
#include <stdexcept>

namespace correlation::calculators {

namespace {
// Static registration of the calculator in the factory
const bool REGISTERED = CalculatorFactory::registerTypeSafe<DADCalculator>("DADCalculator");

struct HistogramParameters {
  size_t num_bins;
  real_t theta_min;
  real_t bin_width;
};

struct DihedralProcessParameters {
  std::span<const real_t> angles_rad;
  std::vector<real_t> *partial_hist{nullptr};
  real_t bin_width{0.0};
  size_t num_bins{0};
  real_t theta_min{0.0};
  real_t theta_max{0.0};
};

struct DihedralPopulationParams {
  std::span<const correlation::core::Element> elements;
  const correlation::analysis::StructureAnalyzer *neighbors{nullptr};
  real_t bin_width{0.0};
  size_t num_bins{0};
  real_t theta_min{0.0};
  real_t theta_max{0.0};
};

struct NormalizeParams {
  std::map<std::string, std::vector<real_t>> *partials{nullptr};
  std::vector<real_t> *total_f{nullptr};
  size_t num_bins{0};
  real_t bin_width{0.0};
};

/**
 * @brief Helper to initialize the Dihedral-Angle Distribution histogram.
 */
correlation::analysis::Histogram initializeHistogram(HistogramParameters const &params) {
  correlation::analysis::Histogram f_dihedral;
  f_dihedral.x_label = "φ";
  f_dihedral.title = "Dihedral-Angle Distribution";
  f_dihedral.y_label = "P(φ)";
  f_dihedral.x_unit = "°";
  f_dihedral.y_unit = "°⁻¹";
  f_dihedral.description = "Dihedral Angle Distribution";
  f_dihedral.file_suffix = "_DAD";
  f_dihedral.bins.resize(params.num_bins);
  for (size_t idx = 0; idx < params.num_bins; ++idx) {
    f_dihedral.bins[idx] =
        params.theta_min + (static_cast<real_t>(idx) + static_cast<real_t>(0.5)) * params.bin_width;
  }
  return f_dihedral;
}

/**
 * @brief Helper to process and bin a vector of dihedral angles.
 */
void processDihedralAngles(DihedralProcessParameters const &params) {
  if (params.partial_hist == nullptr) {
    return;
  }
  for (const auto &angle_rad : params.angles_rad) {
    if (!std::isfinite(angle_rad)) {
      continue;
    }
    real_t angle_deg = std::remainder(angle_rad * static_cast<real_t>(correlation::math::RAD_TO_DEG),
                                      static_cast<real_t>(360.0));
    if (angle_deg <= static_cast<real_t>(-180.0)) {
      angle_deg = static_cast<real_t>(180.0);
    }

    if (angle_deg >= params.theta_min && angle_deg <= params.theta_max) {
      auto bin = static_cast<size_t>((angle_deg - params.theta_min) / params.bin_width);

      if (bin == params.num_bins && bin > 0) {
        bin = params.num_bins - 1;
      }

      if (bin < params.num_bins) {
        (*params.partial_hist)[bin]++;
      }
    }
  }
}

/**
 * @brief Helper to sum partial histograms and normalize them.
 */
void normalizeAndScale(NormalizeParams const &params) {
  if (params.partials == nullptr || params.total_f == nullptr) {
    return;
  }
  params.total_f->assign(params.num_bins, static_cast<real_t>(0.0));
  auto total_counts = static_cast<real_t>(0.0);

  for (const auto &[key, partial] : *params.partials) {
    if (key != "Total") {
      for (size_t idx = 0; idx < params.num_bins; ++idx) {
        (*params.total_f)[idx] += partial[idx];
        total_counts += partial[idx];
      }
    }
  }

  if (total_counts >= static_cast<real_t>(1.0)) {
    const auto normalization_factor = static_cast<real_t>(1.0) / (total_counts * params.bin_width);
    for (auto &[key, partial] : *params.partials) {
      for (auto &val : partial) {
        val *= normalization_factor;
      }
    }
  }
}

void accumulateDihedralQuadruplet(const DihedralPopulationParams &params,
                                  const std::vector<real_t> &angles_rad, size_t idx_a, size_t idx_b,
                                  size_t idx_c, size_t idx_d,
                                  correlation::analysis::Histogram &f_dihedral_raw) {
  std::string const key = params.elements[idx_a].symbol + "-" + params.elements[idx_b].symbol +
                          "-" + params.elements[idx_c].symbol + "-" + params.elements[idx_d].symbol;
  auto &partial_hist = f_dihedral_raw.partials[key];
  if (partial_hist.empty()) {
    partial_hist.assign(params.num_bins, 0.0);
  }
  processDihedralAngles({
      .angles_rad = angles_rad,
      .partial_hist = &partial_hist,
      .bin_width = params.bin_width,
      .num_bins = params.num_bins,
      .theta_min = params.theta_min,
      .theta_max = params.theta_max,
  });
}

/**
 * @brief Helper to populate raw dihedral angle histograms across all element quadruplets.
 */
void populateAllDihedrals(const DihedralPopulationParams &params,
                          correlation::analysis::Histogram &f_dihedral_raw) {
  if (params.neighbors == nullptr) {
    return;
  }
  const size_t num_elements = params.elements.size();
  for (size_t idx_a = 0; idx_a < num_elements; ++idx_a) {
    for (size_t idx_b = 0; idx_b < num_elements; ++idx_b) {
      for (size_t idx_c = 0; idx_c < num_elements; ++idx_c) {
        for (size_t idx_d = 0; idx_d < num_elements; ++idx_d) {
          if (std::tie(idx_a, idx_b, idx_c, idx_d) > std::tie(idx_d, idx_c, idx_b, idx_a)) {
            continue;
          }
          const auto &angles_rad = params.neighbors->dihedrals()[idx_a][idx_b][idx_c][idx_d];
          if (!angles_rad.empty()) {
            accumulateDihedralQuadruplet(params, angles_rad, idx_a, idx_b, idx_c, idx_d,
                                         f_dihedral_raw);
          }
        }
      }
    }
  }
}
} // namespace

void DADCalculator::calculateFrame(correlation::analysis::DistributionFunctions &dists,
                                   const correlation::analysis::AnalysisSettings &settings) const {
  auto results = calculate(dists.cell(), dists.neighbors(), settings.dihedral_bin_width);
  for (auto &[name, hist] : results) {
    dists.addHistogram(name, std::move(hist));
  }
}

std::map<std::string, correlation::analysis::Histogram>
DADCalculator::calculate(const correlation::core::Cell &cell,
                         const correlation::analysis::StructureAnalyzer *neighbors,
                         real_t bin_width) {
  if (bin_width <= 0) {
    throw std::invalid_argument("Bin width must be positive");
  }
  if (neighbors == nullptr) {
    throw std::logic_error("Cannot calculate DAD. Neighbor list has not been computed.");
  }

  // Dihedral angles are from -180 to 180 degrees.
  const auto theta_min = static_cast<real_t>(-180.0);
  const auto theta_max = static_cast<real_t>(180.0);
  const real_t theta_range = theta_max - theta_min;

  const auto &elements = cell.elements();
  const size_t num_elements = elements.size();
  if (num_elements == 0) {
    return {};
  }

  const auto num_bins =
      std::max<size_t>(1, static_cast<size_t>(std::ceil(theta_range / bin_width)));
  correlation::analysis::Histogram f_dihedral_raw = initializeHistogram({
      .num_bins = num_bins,
      .theta_min = theta_min,
      .bin_width = bin_width,
  });
  f_dihedral_raw.title = "DAD (Raw Counts)";
  f_dihedral_raw.y_label = "Counts";
  f_dihedral_raw.y_unit = "counts";
  f_dihedral_raw.file_suffix = "_DAD_raw";

  correlation::analysis::Histogram f_dihedral = initializeHistogram({
      .num_bins = num_bins,
      .theta_min = theta_min,
      .bin_width = bin_width,
  });

  populateAllDihedrals(
      {
          .elements = elements,
          .neighbors = neighbors,
          .bin_width = bin_width,
          .num_bins = num_bins,
          .theta_min = theta_min,
          .theta_max = theta_max,
      },
      f_dihedral_raw);

  auto &total_raw = f_dihedral_raw.partials["Total"];
  total_raw.assign(num_bins, static_cast<real_t>(0.0));
  for (const auto &[key, partial] : f_dihedral_raw.partials) {
    if (key != "Total") {
      for (size_t idx = 0; idx < num_bins; ++idx) {
        total_raw[idx] += partial[idx];
      }
    }
  }

  f_dihedral.partials = f_dihedral_raw.partials;

  normalizeAndScale({
      .partials = &f_dihedral.partials,
      .total_f = &f_dihedral.partials["Total"],
      .num_bins = num_bins,
      .bin_width = bin_width,
  });

  std::map<std::string, correlation::analysis::Histogram> results;
  results["DAD"] = std::move(f_dihedral);
  results["DAD_raw"] = std::move(f_dihedral_raw);
  return results;
}

} // namespace correlation::calculators
