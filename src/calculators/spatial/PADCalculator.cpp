/**
 * @file PADCalculator.cpp
 * @brief Implementation of the plane angle distribution calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/PADCalculator.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "math/Constants.hpp"
#include "math/Precision.hpp"

#include <stdexcept>

namespace correlation::calculators {

namespace {
// Static registration of the calculator in the factory
const bool REGISTERED = CalculatorFactory::registerTypeSafe<PADCalculator>("PADCalculator");

struct PADSettings {
  real_t bin_width;
  size_t num_bins;
  real_t theta_cut;
};

void populateTripletHistogram(const std::vector<real_t> &angles, PADSettings settings,
                              std::vector<real_t> &partial_hist) {
  for (const auto &angle_rad : angles) {
    auto const angle_deg = static_cast<real_t>(angle_rad * correlation::math::RAD_TO_DEG);

    if (angle_deg <= settings.theta_cut + 1e-5) {
      auto bin = static_cast<size_t>(angle_deg / settings.bin_width);

      if (bin == settings.num_bins && bin > 0) {
        bin = settings.num_bins - 1;
      }

      if (bin < settings.num_bins) {
        partial_hist[bin]++;
      }
    }
  }
}
void normalizePadHistograms(correlation::analysis::Histogram &f_theta_raw,
                            correlation::analysis::Histogram &f_theta, size_t num_bins,
                            real_t bin_width) {
  std::vector<double> total_raw_d(num_bins, 0.0);
  double total_counts = 0.0;

  for (const auto &[key, partial] : f_theta_raw.partials) {
    if (key == "Total") {
      continue;
    }
    for (size_t i = 0; i < num_bins; ++i) {
      const auto val_d = static_cast<double>(partial[i]);
      total_raw_d[i] += val_d;
      total_counts += val_d;
    }
  }

  auto &total_raw = f_theta_raw.partials["Total"];
  total_raw.resize(num_bins);
  for (size_t i = 0; i < num_bins; ++i) {
    total_raw[i] = static_cast<real_t>(total_raw_d[i]);
  }

  f_theta.partials = f_theta_raw.partials;

  if (total_counts > 0.0) {
    const double normalization_factor = 1.0 / (total_counts * static_cast<double>(bin_width));
    for (auto &[key, partial] : f_theta.partials) {
      for (auto &val : partial) {
        val = static_cast<real_t>(static_cast<double>(val) * normalization_factor);
      }
    }
  }
}

} // namespace

void PADCalculator::calculateFrame(correlation::analysis::DistributionFunctions &dists,
                                   const correlation::analysis::AnalysisSettings &settings) const {
  auto results = calculate(dists.cell(), dists.neighbors(), settings.angle_bin_width);
  for (auto &[name, hist] : results) {
    dists.addHistogram(name, std::move(hist));
  }
}

std::map<std::string, correlation::analysis::Histogram>
PADCalculator::calculate(const correlation::core::Cell &cell,
                         const correlation::analysis::StructureAnalyzer *neighbors,
                         real_t bin_width) {
  if (bin_width <= 0) {
    throw std::invalid_argument("Bin width must be positive");
  }
  if (neighbors == nullptr) {
    throw std::logic_error("Cannot calculate PAD. Neighbor list has not been computed.");
  }

  const real_t theta_cut = 180.0;

  const auto &elements = cell.elements();
  const size_t num_elements = elements.size();
  if (num_elements == 0) {
    return {};
  }

  const auto num_bins =
      std::max<size_t>(1, static_cast<size_t>(std::ceil(theta_cut / bin_width)));

  correlation::analysis::Histogram f_theta_raw;
  f_theta_raw.x_label = "θ";
  f_theta_raw.title = "PAD(θ) RAW";
  f_theta_raw.y_label = "Counts";
  f_theta_raw.x_unit = "°";
  f_theta_raw.y_unit = "counts";
  f_theta_raw.description = "Plane-Angle Distribution (Raw Counts)";
  f_theta_raw.file_suffix = "_PAD_raw";
  f_theta_raw.bins.resize(num_bins);

  correlation::analysis::Histogram f_theta;
  f_theta.x_label = "θ";
  f_theta.title = "PAD(θ) Normalized";
  f_theta.y_label = "P(θ)";
  f_theta.x_unit = "°";
  f_theta.y_unit = "°⁻¹";
  f_theta.description = "Plane-Angle Distribution (Normalized)";
  f_theta.file_suffix = "_PAD";
  f_theta.bins.resize(num_bins);

  for (size_t i = 0; i < num_bins; ++i) {
    const real_t bin_val = (static_cast<real_t>(i) + static_cast<real_t>(0.5)) * bin_width;
    f_theta_raw.bins[i] = bin_val;
    f_theta.bins[i] = bin_val;
  }

  const auto &angle_tensor = neighbors->angles();
  for (size_t i = 0; i < num_elements; ++i) {
    for (size_t j = 0; j < num_elements; ++j) {
      for (size_t k = j; k < num_elements; ++k) {
        std::string const key =
            elements[j].symbol + "-" + elements[i].symbol + "-" + elements[k].symbol;
        auto &partial_hist = f_theta_raw.partials[key];
        partial_hist.assign(num_bins, 0.0);

        if (j < angle_tensor.size() && i < angle_tensor[j].size() &&
            k < angle_tensor[j][i].size()) {
          populateTripletHistogram(angle_tensor[j][i][k],
                                   {
                                       .bin_width = bin_width,
                                       .num_bins = num_bins,
                                       .theta_cut = theta_cut,
                                   },
                                   partial_hist);
        }
      }
    }
  }

  normalizePadHistograms(f_theta_raw, f_theta, num_bins, bin_width);

  std::map<std::string, correlation::analysis::Histogram> results;
  results["PAD"] = std::move(f_theta);
  results["PAD_raw"] = std::move(f_theta_raw);
  return results;
}

} // namespace correlation::calculators
