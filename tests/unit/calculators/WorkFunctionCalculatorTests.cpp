/**
 * @file WorkFunctionCalculatorTests.cpp
 * @brief Unit tests for WorkFunctionCalculator (symmetric slab and manual window).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/WorkFunctionCalculator.hpp"

#include <gtest/gtest.h>
#include <vector>

namespace correlation::calculators::volumetric {
namespace {

core::VolumetricGrid makeStepGrid(size_t dim_x, size_t dim_y, size_t dim_z) {
  const core::Cell cell(math::Vector3<real_t>{4.0F, 0.0F, 0.0F},
                        math::Vector3<real_t>{0.0F, 4.0F, 0.0F},
                        math::Vector3<real_t>{0.0F, 0.0F, 20.0F});
  std::vector<double> vals(dim_x * dim_y * dim_z, 0.0);
  for (size_t ix = 0U; ix < dim_x; ++ix) {
    for (size_t iy = 0U; iy < dim_y; ++iy) {
      for (size_t iz = 0U; iz < dim_z; ++iz) {
        vals[(ix * dim_y + iy) * dim_z + iz] = (iz >= 10U && iz < 30U) ? -8.0 : 5.25;
      }
    }
  }
  return {cell, {dim_x, dim_y, dim_z}, std::move(vals), "LOCPOT", "eV"};
}

TEST(WorkFunctionCalculatorTests, ExactStepPotentialAndDipoleAsymmetry) {
  const auto grid = makeStepGrid(2U, 2U, 40U);
  const auto res = WorkFunctionCalculator::calculate(grid, 1.0);
  ASSERT_TRUE(res.has_value()) << res.error();
  const auto &wf_res = res.value();
  EXPECT_NEAR(wf_res.vacuum_level_ev, 5.25, 1e-6);
  EXPECT_NEAR(wf_res.work_function_ev, 4.25, 1e-6);
  EXPECT_NEAR(wf_res.vacuum_std_ev, 0.0, 1e-6);
}

TEST(WorkFunctionCalculatorTests, ManualWindowOverrideWorks) {
  const core::Cell cell(math::Vector3<real_t>{4.0F, 0.0F, 0.0F},
                        math::Vector3<real_t>{0.0F, 4.0F, 0.0F},
                        math::Vector3<real_t>{0.0F, 0.0F, 20.0F});
  const std::vector<double> vals(static_cast<size_t>(2U) * 2U * 40U, 4.8);
  const core::VolumetricGrid grid(cell, {2U, 2U, 40U}, vals, "LOCPOT", "eV");

  WorkFunctionOptions opts{};
  opts.manual_window_a = std::make_pair(0.0, 4.0);
  const auto res = WorkFunctionCalculator::calculate(grid, 0.6, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_NEAR(res.value().work_function_ev, 4.2, 1e-6);
}

} // namespace
} // namespace correlation::calculators::volumetric
