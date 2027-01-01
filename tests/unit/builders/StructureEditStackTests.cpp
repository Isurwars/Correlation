/**
 * @file StructureEditStackTests.cpp
 * @brief Unit tests for undoable StructureEditStack (add, delete, translate, substitute, constraints).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "builders/StructureEditStack.hpp"

#include <array>
#include <gtest/gtest.h>

namespace correlation::builders {
namespace {

core::Cell makeInitialCell() {
  core::Cell cell({static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(1.0), static_cast<real_t>(1.0),
                      static_cast<real_t>(1.0)});
  return cell;
}

TEST(StructureEditStackTests, SupportsFullUndoRedoCycleAcrossAllOperations) {
  StructureEditStack stack(makeInitialCell());
  EXPECT_FALSE(stack.canUndo());

  ASSERT_TRUE(stack.addAtom("O", {static_cast<real_t>(2.0), static_cast<real_t>(2.0),
                                  static_cast<real_t>(2.0)}).has_value());
  EXPECT_EQ(stack.currentCell().atomCount(), 2U);

  const std::array<std::size_t, 1> idx0{0U};
  ASSERT_TRUE(stack.setMovableFlags(idx0, {false, false, false}).has_value());
  EXPECT_TRUE(stack.selectiveDynamics().enabled());
  EXPECT_FALSE(stack.selectiveDynamics().movable_flags[0][0]);

  ASSERT_TRUE(stack.translateAtoms(idx0, {static_cast<real_t>(0.5), static_cast<real_t>(0.0),
                                          static_cast<real_t>(0.0)}).has_value());
  EXPECT_NEAR(static_cast<double>(stack.currentCell().atoms()[0].position().x()), 1.5, 1e-5);

  ASSERT_TRUE(stack.substituteAtom(1U, "N").has_value());
  EXPECT_EQ(stack.currentCell().atoms()[1].element().symbol, "N");

  const std::array<std::size_t, 1> idx1{1U};
  ASSERT_TRUE(stack.deleteAtoms(idx1).has_value());
  EXPECT_EQ(stack.currentCell().atomCount(), 1U);

  EXPECT_TRUE(stack.undo());
  EXPECT_EQ(stack.currentCell().atomCount(), 2U);
  EXPECT_TRUE(stack.redo());
  EXPECT_EQ(stack.currentCell().atomCount(), 1U);
}

} // namespace
} // namespace correlation::builders
