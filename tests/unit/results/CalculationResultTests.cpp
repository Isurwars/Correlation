/**
 * @file CalculationResultTests.cpp
 * @brief Unit tests for CalculationResult data structures and accessors.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/CalculationResult.hpp"

#include <gtest/gtest.h>

#include <stdexcept>

namespace correlation::results {

TEST(CalculationResultTests, StressPressureAndForces) {
  CalculationResult res;
  res.origin = CodeOrigin::CASTEP;
  res.stress = StressTensor{{{
      {-3.0, 0.0, 0.0},
      {0.0, -6.0, 0.0},
      {0.0, 0.0, -9.0},
  }}};
  res.forces_ev_a = {{0.0, 3.0, 4.0}, {1.0, 0.0, 0.0}};

  EXPECT_EQ(toString(res.origin), "CASTEP");
  EXPECT_NEAR(res.stress->pressureGPa(), 6.0, 1e-12);
  EXPECT_NEAR(res.maxForceMagnitude(), 5.0, 1e-12);
}

TEST(CalculationResultTests, ElectronicBandsAndPdosIndexing) {
  ElectronicBands bands;
  bands.num_spins = 2;
  bands.num_kpoints = 2;
  bands.num_bands = 3;
  bands.eigenvalues_ev = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};

  EXPECT_DOUBLE_EQ(bands.eigenvalue(0, 1, 2), 6.0);
  EXPECT_DOUBLE_EQ(bands.eigenvalue(1, 0, 1), 8.0);
  EXPECT_DOUBLE_EQ(bands.occupation(0, 0, 0), 0.0);
  EXPECT_THROW((void)bands.eigenvalue(2, 0, 0), std::out_of_range);

  PdosWeights pdos;
  pdos.num_spins = 1;
  pdos.num_kpoints = 1;
  pdos.num_bands = 2;
  pdos.num_orbitals = 2;
  pdos.weights = {0.25, 0.75, 0.40, 0.60};

  EXPECT_DOUBLE_EQ(pdos.weight(0, 0, 1, 0), 0.40);
  EXPECT_THROW((void)pdos.weight(0, 0, 0, 2), std::out_of_range);
}

TEST(CalculationResultTests, FindGridAndThermoSeries) {
  CalculationResult res;
  core::Cell cell({static_cast<real_t>(3.0), static_cast<real_t>(3.0), static_cast<real_t>(3.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  res.grids.emplace_back(cell, std::array<size_t, 3>{2, 2, 2}, "charge_density", "e/A^3");

  EXPECT_TRUE(res.hasGrids());
  ASSERT_NE(res.findGrid("charge_density"), nullptr);
  EXPECT_EQ(res.findGrid("missing"), nullptr);

  ThermoSeries ts;
  ts.column_names = {"Step", "Temp"};
  ts.columns["Step"] = {0.0, 10.0, 20.0};
  ts.columns["Temp"] = {300.0, 305.0, 298.0};
  EXPECT_EQ(ts.rowCount(), 3U);
  EXPECT_TRUE(ts.hasColumn("Temp"));
  EXPECT_FALSE(ts.hasColumn("Press"));
}

TEST(CalculationResultTests, DielectricDosAndProjectionStore) {
  DielectricData diel;
  diel.born_charges = {
      {{{2.07, 0.0, 0.0}, {0.0, 2.07, 0.0}, {0.0, 0.0, 2.07}}},
      {{{-2.06, 0.0, 0.0}, {0.0, -2.06, 0.0}, {0.0, 0.0, -2.06}}},
  };
  EXPECT_NEAR(diel.bornAcousticSumRuleResidual(), 0.01, 1e-12);

  DosData dos;
  dos.num_spins = 2;
  dos.num_ions = 1;
  dos.energies_ev = {-1.0, 0.0, 1.0};
  dos.orbital_labels = {"s", "p"};
  dos.partial_dos = {
      0.1F, 0.2F, 0.3F, // spin 0, s
      0.4F, 0.5F, 0.6F, // spin 0, p
      0.7F, 0.8F, 0.9F, // spin 1, s
      1.0F, 1.1F, 1.2F, // spin 1, p
  };
  EXPECT_FLOAT_EQ(dos.partial(0, 1, 0, 2), 0.9F);
  EXPECT_THROW((void)dos.partial(1, 0, 0, 0), std::out_of_range);

  ProjectionStore proj;
  proj.num_spins = 1;
  proj.num_kpoints = 2;
  proj.num_bands = 2;
  proj.num_ions = 2;
  proj.num_orbitals = 2;
  proj.kept_ions = {0, 2};
  proj.orbital_labels = {"s", "p"};
  proj.data.assign(16U, 0.0F);
  proj.data[4U] = 0.25F; // k=0, b=1, ion=0, s
  proj.data[7U] = 0.50F; // k=0, b=1, ion=1, p
  EXPECT_FLOAT_EQ(proj.at(0, 0, 1, 0, 0), 0.25F);
  EXPECT_NEAR(proj.stateSum(0, 0, 1), 0.75, 1e-6);
  EXPECT_EQ(proj.memoryBytes(), 16U * sizeof(float));
  EXPECT_THROW((void)proj.at(0, 0, 1, 2, 0), std::out_of_range);
}

} // namespace correlation::results
