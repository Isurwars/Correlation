/**
 * @file SurfaceMeshCalculatorTests.cpp
 * @brief Analytical sphere, Connolly SES/SAS, Gaussian density, and open-vs-closed porosity
 * verification tests for SurfaceMeshCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/spatial/SurfaceMeshCalculator.hpp"
#include "core/Cell.hpp"

#include <gtest/gtest.h>

using namespace correlation::calculators;
using namespace correlation::core;
using namespace correlation::math;
using correlation::real_t;

namespace {

[[nodiscard]] Vector3<real_t> vec3r(double x_val, double y_val, double z_val) noexcept {
  return {static_cast<real_t>(x_val), static_cast<real_t>(y_val), static_cast<real_t>(z_val)};
}

constexpr double K_PI = 3.14159265358979323846;

} // namespace

TEST(SurfaceMeshCalculatorTests, FactoryRegistersSurfaceMeshAndPresetsMatchLiterature) {
  EXPECT_NE(CalculatorFactory::instance().getCalculator("SurfaceMesh"), nullptr);
  EXPECT_FLOAT_EQ(SurfaceMeshCalculator::probeRadiusForGas(ProbeGas::Helium), 1.28F);
  EXPECT_FLOAT_EQ(SurfaceMeshCalculator::probeRadiusForGas(ProbeGas::Nitrogen), 1.86F);
  EXPECT_FLOAT_EQ(SurfaceMeshCalculator::getVdwRadius("C"), 1.70F);
}

TEST(SurfaceMeshCalculatorTests, SingleSphereAnalyticalConnollySesAndSasVolumesAndAreas) {
  // Single Carbon atom (vdW R = 1.70 A) in a 16x16x16 A periodic box with Helium probe (1.28 A).
  // For an isolated sphere:
  //   Connolly SES solid volume == vdW sphere volume = (4/3)*pi*R^3 ≈ 20.5795 A^3
  //   Connolly SES area         == 4*pi*R^2           ≈ 36.3168 A^2
  //   SAS excluded volume       == (4/3)*pi*(R+r_p)^3 ≈ 110.850 A^3
  //   SAS area                  == 4*pi*(R+r_p)^2     ≈ 111.594 A^2
  Cell cell(vec3r(16.0, 0.0, 0.0), vec3r(0.0, 16.0, 0.0), vec3r(0.0, 0.0, 16.0));
  cell.addAtom("C", vec3r(8.0, 8.0, 8.0));

  SurfaceMeshParams ses_params;
  ses_params.mode = SurfaceMeshMode::ConnollySES;
  ses_params.probe_gas = ProbeGas::Helium;
  ses_params.grid_spacing = 0.25F;
  ses_params.max_grid_dim = 64U;
  const auto ses = SurfaceMeshCalculator::analyze(cell, ses_params);

  const double r_vdw = 1.70;
  const double expected_ses_vol = (4.0 / 3.0) * K_PI * r_vdw * r_vdw * r_vdw;
  const double expected_ses_area = 4.0 * K_PI * r_vdw * r_vdw;

  EXPECT_NEAR(ses.solid_volume_ang3, expected_ses_vol, 3.0);
  EXPECT_NEAR(ses.surface_area_ang2, expected_ses_area, 3.5);
  EXPECT_EQ(ses.open_pore_channels, 1U);
  EXPECT_EQ(ses.closed_pore_cavities, 0U);
  EXPECT_GT(ses.mesh.vertices.size(), 100U);
  EXPECT_GT(ses.gravimetric_surface_area_m2g, 1000.0);
  EXPECT_GT(ses.bulk_density_gcm3, 0.0);
  EXPECT_GT(ses.skeletal_density_gcm3, ses.bulk_density_gcm3);

  SurfaceMeshParams sas_params = ses_params;
  sas_params.mode = SurfaceMeshMode::SolventAccessibleSAS;
  const auto sas = SurfaceMeshCalculator::analyze(cell, sas_params);

  const double r_sas = 1.70 + 1.28;
  const double expected_sas_vol = (4.0 / 3.0) * K_PI * r_sas * r_sas * r_sas;
  const double expected_sas_area = 4.0 * K_PI * r_sas * r_sas;
  EXPECT_NEAR(sas.solid_volume_ang3, expected_sas_vol, 5.0);
  EXPECT_NEAR(sas.surface_area_ang2, expected_sas_area, 5.0);
}

TEST(SurfaceMeshCalculatorTests, GaussianDensityModeExtractsValidMeshAndPorosity) {
  Cell cell(vec3r(12.0, 0.0, 0.0), vec3r(0.0, 12.0, 0.0), vec3r(0.0, 0.0, 12.0));
  cell.addAtom("Si", vec3r(6.0, 6.0, 6.0));
  cell.addAtom("O", vec3r(7.6, 6.0, 6.0));

  SurfaceMeshParams params;
  params.mode = SurfaceMeshMode::GaussianDensity;
  params.grid_spacing = 0.30F;
  params.max_grid_dim = 48U;
  const auto res = SurfaceMeshCalculator::analyze(cell, params);

  EXPECT_GT(res.solid_volume_ang3, 0.0);
  EXPECT_LT(res.solid_volume_ang3, res.cell_volume_ang3);
  EXPECT_GT(res.surface_area_ang2, 10.0);
  EXPECT_GT(res.mesh.indices.size(), 30U);
}
