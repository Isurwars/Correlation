/**
 * @file InfraredRamanCalculatorTests.cpp
 * @brief Physics validation tests for InfraredRamanCalculator (Born acoustic sum rule & GaAs
 *        VASP LEPSILON OUTCAR).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/InfraredRamanCalculator.hpp"
#include "results/parsers/VaspOutcarParser.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <vector>

namespace {

using correlation::calculators::phonon::InfraredRamanCalculator;
using correlation::calculators::phonon::VibrationalSpectrumOptions;
using correlation::results::DielectricData;
using correlation::results::PhononData;
using correlation::results::PhononMode;
using correlation::results::parsers::VaspOutcarParser;

TEST(InfraredRamanCalculatorTests, AcousticModesVanishAndOpticalModesAreIrActive) {
  // Synthetic diatomic polar crystal (e.g. GaAs): 2 atoms with opposite Born charges +2.1 / -2.1.
  DielectricData diel;
  diel.born_charges.resize(2U);
  diel.born_charges[0] = {{{2.1, 0.0, 0.0}, {0.0, 2.1, 0.0}, {0.0, 0.0, 2.1}}};
  diel.born_charges[1] = {{{-2.1, 0.0, 0.0}, {0.0, -2.1, 0.0}, {0.0, 0.0, -2.1}}};

  PhononData phonons;
  phonons.qpoints.push_back({0.0, 0.0, 0.0});
  phonons.qpoint_weights.push_back(1.0);
  std::vector<PhononMode> gamma_modes;

  // Mode 0: pure acoustic translation along x -> zero IR intensity.
  PhononMode acoustic_x;
  acoustic_x.frequency_cm1 = 0.0;
  acoustic_x.eigenvectors = {{0.70710678, 0.0, 0.0}, {0.70710678, 0.0, 0.0}};
  gamma_modes.push_back(acoustic_x);

  // Mode 1: out-of-phase optical stretch along x (real) -> strong IR intensity.
  PhononMode optical_x;
  optical_x.frequency_cm1 = 270.0;
  optical_x.eigenvectors = {{0.70710678, 0.0, 0.0}, {-0.70710678, 0.0, 0.0}};
  gamma_modes.push_back(optical_x);

  // Mode 2: same optical stretch with pure imaginary phase (i * evec) -> identical IR intensity.
  PhononMode optical_imag;
  optical_imag.frequency_cm1 = 270.0;
  optical_imag.eigenvectors = {{{{0.0, 0.70710678}, {0.0, 0.0}, {0.0, 0.0}}},
                               {{{0.0, -0.70710678}, {0.0, 0.0}, {0.0, 0.0}}}};
  gamma_modes.push_back(optical_imag);

  phonons.modes_by_qpoint.push_back(gamma_modes);

  const std::vector<double> masses = {69.723, 74.922};
  VibrationalSpectrumOptions opts;
  opts.freq_min_cm1 = 0.0;
  opts.freq_max_cm1 = 500.0;
  opts.num_points = 501U;
  opts.fwhm_cm1 = 10.0;

  const auto res = InfraredRamanCalculator::calculate(phonons, diel, masses, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_EQ(res.value().ir_intensities.size(), 3U);
  EXPECT_LT(res.value().ir_intensities[0], 1e-4);
  EXPECT_GT(res.value().ir_intensities[1], 0.1);
  EXPECT_NEAR(res.value().ir_intensities[2], res.value().ir_intensities[1], 1e-6);
  ASSERT_EQ(res.value().ir_spectrum.size(), 501U);
  // Peak of broadened IR spectrum should lie at 270 cm^-1.
  const auto max_it =
      std::max_element(res.value().ir_spectrum.begin(), res.value().ir_spectrum.end());
  const auto peak_idx = static_cast<size_t>(max_it - res.value().ir_spectrum.begin());
  EXPECT_NEAR(res.value().frequencies_cm1[peak_idx], 270.0, 2.0);
}

void checkPhononsIfPresent(const correlation::results::CalculationResult &parsed) {
  if (!parsed.phonons.has_value() || !parsed.dielectric.has_value()) {
    return;
  }
  const std::vector<double> masses(parsed.dielectric.value().born_charges.size(), 72.0);
  const auto ir_res =
      InfraredRamanCalculator::calculate(parsed.phonons.value(), parsed.dielectric.value(), masses);
  ASSERT_TRUE(ir_res.has_value()) << ir_res.error();
  EXPECT_FALSE(ir_res.value().ir_intensities.empty());
}

TEST(InfraredRamanCalculatorTests, ParsesVaspGaAsLepsilonOutcarAndComputesIr) {
  const std::filesystem::path fixture_path =
      std::filesystem::path(__FILE__).parent_path().parent_path().parent_path() /
      "data/vasp/gaas_lepsilon/OUTCAR";
  ASSERT_TRUE(std::filesystem::exists(fixture_path)) << fixture_path;

  const VaspOutcarParser parser;
  const auto parsed = parser.parse(fixture_path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  ASSERT_TRUE(parsed.value().dielectric.has_value());
  ASSERT_FALSE(parsed.value().dielectric.value().born_charges.empty());
  checkPhononsIfPresent(parsed.value());
}

} // namespace
