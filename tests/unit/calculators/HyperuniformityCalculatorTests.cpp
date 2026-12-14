// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "analysis/DistributionFunctions.hpp"
#include "calculators/order/HyperuniformityCalculator.hpp"
#include "core/Cell.hpp"

#include "../../CrystalTestHelper.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <random>
#include <vector>

using correlation::real_t;

namespace correlation::calculators {

namespace {
/**
 * @brief Struct to hold the parameters for creating a random cell.
 */

struct CreateRandomCellParams {
  double box_length;
  size_t num_atoms;
};

/**
 * @brief Portable 53-bit uniform double generator in [0, 1) to guarantee bit-for-bit reproducible
 * random sampling across compilers and platforms.
 */
[[nodiscard]] double generateCanonicalPortable(std::mt19937_64 &rng) noexcept {
  const uint64_t val = rng();
  return static_cast<double>(val >> 11U) * (1.0 / 9007199254740992.0);
}

/**
 * @brief Safely fits log(variance) vs log(R) using least squares with strict non-finite guards.
 */
template <typename T, typename U>
[[nodiscard]] double fitSlope(const std::vector<T> &bins, const std::vector<U> &var, double r_min,
                              double r_max, double var_threshold = 1e-4) {
  double sum_x = 0.0;
  double sum_y = 0.0;
  double sum_xx = 0.0;
  double sum_xy = 0.0;
  int count = 0;

  const size_t num_points = std::min(bins.size(), var.size());
  for (size_t k = 0; k < num_points; ++k) {
    const auto r_val = static_cast<double>(bins[k]);
    const auto v_val = static_cast<double>(var[k]);

    if (r_val > r_min && r_val < r_max && std::isfinite(v_val) && v_val > var_threshold) {
      const double log_r = std::log(r_val);
      const double log_var = std::log(v_val);

      if (std::isfinite(log_r) && std::isfinite(log_var)) {
        sum_x += log_r;
        sum_y += log_var;
        sum_xx += log_r * log_r;
        sum_xy += log_r * log_var;
        ++count;
      }
    }
  }

  if (count < 3) {
    return -1.0;
  }

  const auto count_d = static_cast<double>(count);
  const double denom = count_d * sum_xx - sum_x * sum_x;
  if (!std::isfinite(denom) || std::abs(denom) < 1e-12) {
    return -1.0;
  }

  const double slope = (count_d * sum_xy - sum_x * sum_y) / denom;
  return std::isfinite(slope) ? slope : -1.0;
}

/**
 * @brief Helper to create a simple cubic (SC) lattice cell.
 *
 * Creates a cubic box of side L with atoms placed on a regular grid
 * with spacing `a` (lattice constant). The number of atoms per axis
 * is n = L / a.
 */
correlation::core::Cell createSCLattice(real_t box_length, int atoms_per_axis) {
  real_t const lattice_constant = box_length / static_cast<real_t>(atoms_per_axis);
  return correlation::testing::crystals::createSimpleCubicCell(
      lattice_constant, "Ar", atoms_per_axis, atoms_per_axis, atoms_per_axis);
}

/**
 * @brief Helper to create a cell with randomly placed atoms (Poisson process).
 *
 * Uses a fixed seed for reproducibility.
 */
correlation::core::Cell createRandomCell(CreateRandomCellParams params) {
  correlation::core::Cell cell({
      static_cast<real_t>(params.box_length),
      static_cast<real_t>(params.box_length),
      static_cast<real_t>(params.box_length),
      static_cast<real_t>(90.0),
      static_cast<real_t>(90.0),
      static_cast<real_t>(90.0),
  });
  std::seed_seq seed{12345};
  std::mt19937_64 rng(seed);
  for (size_t i = 0; i < params.num_atoms; ++i) {
    const auto x_pos = static_cast<real_t>(generateCanonicalPortable(rng) * params.box_length);
    const auto y_pos = static_cast<real_t>(generateCanonicalPortable(rng) * params.box_length);
    const auto z_pos = static_cast<real_t>(generateCanonicalPortable(rng) * params.box_length);
    cell.addAtom("Ar", {x_pos, y_pos, z_pos});
  }
  return cell;
}

class HyperuniformityCalculatorTests : public ::testing::Test {};

} // namespace

// =============================================================================
// Basic functionality tests
// =============================================================================

TEST_F(HyperuniformityCalculatorTests, ReturnsEmptyForEmptyCell) {
  const correlation::core::Cell cell({10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  const auto results = HyperuniformityCalculator::calculate(cell, {
                                                                      .num_samples = 100,
                                                                      .r_bin_width = 0.5,
                                                                  });
  EXPECT_TRUE(results.empty());
}

TEST_F(HyperuniformityCalculatorTests, ReturnsEmptyForTinyBox) {
  // Box too small: L/2 = 1.5, which is < r_min=2.0
  correlation::core::Cell cell({3.0, 3.0, 3.0, 90.0, 90.0, 90.0});
  cell.addAtom("Ar", {1.5, 1.5, 1.5});
  const auto results = HyperuniformityCalculator::calculate(cell, {
                                                                      .num_samples = 100,
                                                                      .r_bin_width = 0.5,
                                                                  });
  EXPECT_TRUE(results.empty());
}

namespace {
void verifyVarianceNonNegative(const std::vector<real_t> &variances) {
  for (const auto variance : variances) {
    EXPECT_GE(variance, -1e-9); // Allow tiny numerical errors
  }
}

void verifyHistogramsBasic(const correlation::analysis::Histogram &sigma2,
                           const correlation::analysis::Histogram &chi_h) {
  EXPECT_FALSE(sigma2.bins.empty());
  EXPECT_FALSE(chi_h.bins.empty());
  EXPECT_EQ(sigma2.bins.size(), chi_h.bins.size());
  EXPECT_TRUE(sigma2.partials.contains("Total"));
  EXPECT_TRUE(chi_h.partials.contains("Total"));
}

void verifyHyperuniformityResults(
    const std::map<std::string, correlation::analysis::Histogram> &results) {
  ASSERT_TRUE(results.contains("sigma2_N"));
  ASSERT_TRUE(results.contains("chi_H"));

  const auto &sigma2 = results.at("sigma2_N");
  const auto &chi_h = results.at("chi_H");

  verifyHistogramsBasic(sigma2, chi_h);
  verifyVarianceNonNegative(sigma2.partials.at("Total"));
}
} // namespace

TEST_F(HyperuniformityCalculatorTests, ProducesExpectedHistograms) {
  const auto cell = createSCLattice(20.0, 4);
  const auto results = HyperuniformityCalculator::calculate(cell, {
                                                                      .num_samples = 500,
                                                                      .r_bin_width = 1.0,
                                                                  });
  verifyHyperuniformityResults(results);
}

TEST_F(HyperuniformityCalculatorTests, ThrowsOnInvalidBinWidth) {
  correlation::core::Cell cell({10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  cell.addAtom("Ar", {5.0, 5.0, 5.0});
  EXPECT_THROW((void)HyperuniformityCalculator::calculate(cell,
                                                          {
                                                              .num_samples = 100,
                                                              .r_bin_width = 0.0,
                                                          }),
               std::invalid_argument);
  EXPECT_THROW((void)HyperuniformityCalculator::calculate(cell,
                                                          {
                                                              .num_samples = 100,
                                                              .r_bin_width = -1.0,
                                                          }),
               std::invalid_argument);
}

TEST_F(HyperuniformityCalculatorTests, ThrowsOnZeroSamples) {
  correlation::core::Cell cell({10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  cell.addAtom("Ar", {5.0, 5.0, 5.0});
  EXPECT_THROW((void)HyperuniformityCalculator::calculate(cell,
                                                          {
                                                              .num_samples = 0,
                                                              .r_bin_width = 0.5,
                                                          }),
               std::invalid_argument);
}

// =============================================================================
// Variance scaling tests
// =============================================================================

/**
 * For a Poisson (random) point process, the number variance scales as:
 *   σ²_N(R) ∝ R³  (volume-dominated)
 *
 * We verify this by fitting log(σ²_N) vs log(R) and checking the slope
 * is close to 3.
 */
TEST_F(HyperuniformityCalculatorTests, RandomPointsVarianceScalesAsR3) {
  const auto cell = createRandomCell({
      .box_length = 30.0,
      .num_atoms = 500,
  });
  // Use more samples for statistical stability
  const auto results = HyperuniformityCalculator::calculate(cell, {
                                                                      .num_samples = 5000,
                                                                      .r_bin_width = 0.5,
                                                                  });

  ASSERT_TRUE(results.contains("sigma2_N"));
  const auto &sigma2 = results.at("sigma2_N");

  double const slope = fitSlope(sigma2.bins, sigma2.partials.at("Total"), 2.5, 7.5, 1e-4);
  ASSERT_GT(slope, 0.0) << "Slope computation failed";

  // For Poisson points, slope should be ~3.0
  // Allow generous tolerance due to finite-size effects and random sampling
  EXPECT_GT(slope, 2.0) << "Slope too low for Poisson points (expected ~3.0, got " << slope << ")";
  EXPECT_LT(slope, 4.5) << "Slope too high for Poisson points (expected ~3.0, got " << slope << ")";
}

/**
 * For a perfect lattice (hyperuniform system), the number variance scales as:
 *   σ²_N(R) ∝ R²  (surface-dominated)
 *
 * We verify this by fitting log(σ²_N) vs log(R) and checking the slope
 * is close to 2.
 */
TEST_F(HyperuniformityCalculatorTests, LatticeVarianceScalesAsR2) {
  // Large SC lattice: 8³ = 512 atoms in 40 Å box
  const auto cell = createSCLattice(40.0, 8);
  const auto results = HyperuniformityCalculator::calculate(cell, {
                                                                      .num_samples = 5000,
                                                                      .r_bin_width = 0.5,
                                                                  });

  ASSERT_TRUE(results.contains("sigma2_N"));
  const auto &sigma2 = results.at("sigma2_N");

  double const slope = fitSlope(sigma2.bins, sigma2.partials.at("Total"), 3.0, 9.5, 1e-4);
  ASSERT_GT(slope, 0.0) << "Slope computation failed";

  // For a hyperuniform system, slope should be ~2.0
  // Allow generous tolerance for finite-size effects
  EXPECT_GT(slope, 1.0) << "Slope too low for lattice (expected ~2.0, got " << slope << ")";
  EXPECT_LT(slope, 3.5) << "Slope too high for lattice (expected ~2.0, got " << slope << ")";
}

/**
 * The lattice should have a lower slope than random points, confirming
 * that the hyperuniformity metric can distinguish ordered vs disordered systems.
 */
TEST_F(HyperuniformityCalculatorTests, LatticeHasLowerSlopeThanRandom) {
  // Create both systems with same density
  const auto lattice_cell = createSCLattice(30.0, 6); // 216 atoms
  const auto random_cell = createRandomCell({
      .box_length = 30.0,
      .num_atoms = 216,
  });

  const auto lattice_results =
      HyperuniformityCalculator::calculate(lattice_cell, {
                                                             .num_samples = 3000,
                                                             .r_bin_width = 0.5,
                                                         });
  const auto random_results =
      HyperuniformityCalculator::calculate(random_cell, {
                                                            .num_samples = 3000,
                                                            .r_bin_width = 0.5,
                                                        });

  ASSERT_TRUE(lattice_results.contains("sigma2_N"));
  ASSERT_TRUE(random_results.contains("sigma2_N"));

  double const lattice_slope =
      fitSlope(lattice_results.at("sigma2_N").bins,
               lattice_results.at("sigma2_N").partials.at("Total"), 3.0, 12.0, 1e-4);
  double const random_slope =
      fitSlope(random_results.at("sigma2_N").bins,
               random_results.at("sigma2_N").partials.at("Total"), 3.0, 12.0, 1e-4);

  ASSERT_GT(lattice_slope, 0.0) << "Lattice slope computation failed";
  ASSERT_GT(random_slope, 0.0) << "Random slope computation failed";

  EXPECT_LT(lattice_slope, random_slope)
      << "Lattice (slope=" << lattice_slope << ") should have lower variance scaling "
      << "than random (slope=" << random_slope << ")";
}

// =============================================================================
// Histogram metadata tests
// =============================================================================

TEST_F(HyperuniformityCalculatorTests, HistogramMetadataIsCorrect) {
  const auto cell = createSCLattice(20.0, 4);
  const auto results = HyperuniformityCalculator::calculate(cell, {
                                                                      .num_samples = 100,
                                                                      .r_bin_width = 1.0,
                                                                  });

  ASSERT_TRUE(results.contains("sigma2_N"));
  ASSERT_TRUE(results.contains("chi_H"));

  const auto &sigma2 = results.at("sigma2_N");
  EXPECT_EQ(sigma2.x_label, "R");
  EXPECT_EQ(sigma2.y_label, "σ²_N(R)");
  EXPECT_EQ(sigma2.x_unit, "Å");
  EXPECT_EQ(sigma2.file_suffix, "_sigma2_N");
  EXPECT_FALSE(sigma2.title.empty());
  EXPECT_FALSE(sigma2.description.empty());

  const auto &chi_h = results.at("chi_H");
  EXPECT_EQ(chi_h.x_label, "R");
  EXPECT_EQ(chi_h.y_label, "χ_H(R)");
  EXPECT_EQ(chi_h.x_unit, "Å");
  EXPECT_EQ(chi_h.file_suffix, "_chi_H");
  EXPECT_FALSE(chi_h.title.empty());
  EXPECT_FALSE(chi_h.description.empty());
}

// =============================================================================
// BaseCalculator interface tests
// =============================================================================

TEST_F(HyperuniformityCalculatorTests, CalculatorInterfaceIsCorrect) {
  const HyperuniformityCalculator calc;
  EXPECT_FALSE(calc.getName().empty());
  EXPECT_FALSE(calc.getShortName().empty());
  EXPECT_EQ(calc.getGroup(), "Distributions & Correlations");
  EXPECT_TRUE(calc.isFrameCalculator());
  EXPECT_FALSE(calc.isTrajectoryCalculator());
  EXPECT_FALSE(calc.getDescription().empty());
}

// =============================================================================
// Scalar Hyperuniformity Diagnostics & Classification Tests
// =============================================================================

namespace {

void verifyRealSpaceVerdict(const std::vector<real_t> &radii, const std::vector<real_t> &sigma2,
                            const std::vector<real_t> &chi, double expected_beta,
                            int expected_severity, std::string_view expected_label) {
  const auto diag = HyperuniformityCalculator::computeRealSpaceDiagnostics(radii, sigma2, chi);
  ASSERT_TRUE(diag.has_real_space);
  EXPECT_NEAR(diag.variance_exponent_beta, expected_beta, 1e-2);
  const auto verdict = HyperuniformityCalculator::classifyHyperuniformity(diag);
  EXPECT_EQ(verdict.severity_level, expected_severity);
  EXPECT_EQ(verdict.label, expected_label);
}

void verifyReciprocalVerdict(const std::vector<real_t> &q_bins, const std::vector<real_t> &sq_vals,
                             int expected_severity, std::string_view expected_label) {
  const auto diag = HyperuniformityCalculator::computeReciprocalDiagnostics(q_bins, sq_vals);
  ASSERT_TRUE(diag.has_reciprocal_space);
  const auto verdict = HyperuniformityCalculator::classifyHyperuniformity(diag);
  EXPECT_EQ(verdict.severity_level, expected_severity);
  EXPECT_EQ(verdict.label, expected_label);
}

} // namespace

TEST_F(HyperuniformityCalculatorTests, RealSpaceDiagnosticsDistinguishHyperuniformVsLiquid) {
  std::vector<real_t> radii;
  std::vector<real_t> sigma2_hu;
  std::vector<real_t> chi_hu;
  std::vector<real_t> sigma2_liq;
  std::vector<real_t> chi_liq;

  for (int i = 4; i <= 20; ++i) {
    const auto r = static_cast<real_t>(i) * static_cast<real_t>(0.5);
    radii.push_back(r);
    sigma2_hu.push_back(static_cast<real_t>(0.5) * r * r);
    chi_hu.push_back(static_cast<real_t>(0.1) / r);
    sigma2_liq.push_back(static_cast<real_t>(0.5) * r * r * r);
    chi_liq.push_back(static_cast<real_t>(0.85));
  }

  verifyRealSpaceVerdict(radii, sigma2_hu, chi_hu, 2.0, 1, "Effectively Hyperuniform");
  const auto hu_diag =
      HyperuniformityCalculator::computeRealSpaceDiagnostics(radii, sigma2_hu, chi_hu);
  EXPECT_LT(hu_diag.asymptotic_chi_h, 0.02);

  verifyRealSpaceVerdict(radii, sigma2_liq, chi_liq, 3.0, 0, "Non-Hyperuniform Liquid");
  const auto liq_diag =
      HyperuniformityCalculator::computeRealSpaceDiagnostics(radii, sigma2_liq, chi_liq);
  EXPECT_NEAR(liq_diag.asymptotic_chi_h, 0.85, 1e-3);
}

TEST_F(HyperuniformityCalculatorTests, ReciprocalDiagnosticsComputeTorquatoHAndAlpha) {
  std::vector<real_t> q_bins;
  std::vector<real_t> sq_hu;
  std::vector<real_t> sq_liquid;

  for (int i = 1; i <= 40; ++i) {
    const auto q = static_cast<real_t>(i) * static_cast<real_t>(0.1);
    q_bins.push_back(q);
    // Peak at q = 2.5 Å⁻¹ (S_peak ≈ 2.5)
    const double peak = 2.5 * std::exp(-std::pow((static_cast<double>(q) - 2.5) / 0.35, 2.0));
    const double low_q_hu =
        (i <= 12) ? (1e-4 * static_cast<double>(q) * static_cast<double>(q)) : 0.0;
    const double low_q_liq = 0.15;
    sq_hu.push_back(static_cast<real_t>(low_q_hu + peak));
    sq_liquid.push_back(static_cast<real_t>(low_q_liq + peak));
  }

  verifyReciprocalVerdict(q_bins, sq_hu, 1, "Strongly Hyperuniform");
  const auto hu_diag = HyperuniformityCalculator::computeReciprocalDiagnostics(q_bins, sq_hu);
  EXPECT_LE(hu_diag.torquato_h_index, static_cast<real_t>(1e-4));
  EXPECT_NEAR(hu_diag.low_q_exponent_alpha, 2.0, 0.2);

  verifyReciprocalVerdict(q_bins, sq_liquid, 0, "Non-Hyperuniform Liquid");
  const auto liq_diag = HyperuniformityCalculator::computeReciprocalDiagnostics(q_bins, sq_liquid);
  EXPECT_GT(liq_diag.torquato_h_index, static_cast<real_t>(0.04));
}

} // namespace correlation::calculators
