/**
 * @file PipelineEngineTests.cpp
 * @brief Unit tests for Copy-on-Write PipelineState, prefix-hashed LRU caching in PipelineEngine,
 * and CalculatorModifierAdapter chaining.
 */

#include "pipeline/CalculatorModifierAdapter.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineState.hpp"

#include <gtest/gtest.h>

#include <array>
#include <atomic>
#include <cstdint>
#include <memory>
#include <string>

using namespace correlation;
using namespace correlation::core;
using namespace correlation::pipeline;

namespace {

math::Vector3<real_t> vec3r(double val_x, double val_y, double val_z) {
  return {static_cast<real_t>(val_x), static_cast<real_t>(val_y), static_cast<real_t>(val_z)};
}

[[nodiscard]] Cell buildFccCuCell(int rep_n) {
  constexpr double K_A0 = 3.615;
  const double box_l = static_cast<double>(rep_n) * K_A0;
  Cell cell(vec3r(box_l, 0.0, 0.0), vec3r(0.0, box_l, 0.0), vec3r(0.0, 0.0, box_l));
  constexpr std::array<std::array<double, 3>, 4> K_FCC{
      {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}};
  for (int ix_c = 0; ix_c < rep_n; ++ix_c) {
    for (int iy_c = 0; iy_c < rep_n; ++iy_c) {
      for (int iz_c = 0; iz_c < rep_n; ++iz_c) {
        for (const auto &bas : K_FCC) {
          cell.addAtom("Cu", vec3r((static_cast<double>(ix_c) + bas[0]) * K_A0,
                                   (static_cast<double>(iy_c) + bas[1]) * K_A0,
                                   (static_cast<double>(iz_c) + bas[2]) * K_A0));
        }
      }
    }
  }
  return cell;
}

class CountingAttributeModifier final : public IModifier {
public:
  CountingAttributeModifier(std::string key, double value) : key_(std::move(key)), value_(value) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "test.counting"; }
  [[nodiscard]] std::string_view displayName() const override { return key_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override {
    return hashDouble(fnv1a64(key_), value_);
  }

  void setValue(double val) noexcept { value_ = val; }
  [[nodiscard]] std::size_t executions() const noexcept { return executions_.load(); }

  void apply(PipelineState &state, const EvalContext & /*ctx*/) const override {
    executions_.fetch_add(1U);
    state.setAttribute(key_, value_);
  }

private:
  std::string key_;
  double value_{0.0};
  mutable std::atomic<std::size_t> executions_{0U};
};

} // namespace

TEST(PipelineEngineTests, CopyOnWriteStateSharesMemoryUntilMutation) {
  const PipelineState original(buildFccCuCell(2), 0U);
  PipelineState clone = original;

  EXPECT_EQ(original.cellShareCount(), 2L);
  EXPECT_EQ(original.cellAddress(), clone.cellAddress());

  clone.mutableCell().addAtom("Cu", vec3r(0.1, 0.1, 0.1));
  EXPECT_EQ(original.cellShareCount(), 1L);
  EXPECT_EQ(clone.cellShareCount(), 1L);
  EXPECT_NE(original.cellAddress(), clone.cellAddress());
  EXPECT_EQ(original.cell().atomCount(), 32U);
  EXPECT_EQ(clone.cell().atomCount(), 33U);
}

TEST(PipelineEngineTests, PrefixLruCacheSkipsUpstreamModifiersOnDownstreamTweak) {
  const Cell cell = buildFccCuCell(2);
  const auto upstream = std::make_shared<CountingAttributeModifier>("upstream.val", 1.0);
  const auto downstream = std::make_shared<CountingAttributeModifier>("downstream.val", 10.0);

  PipelineEngine engine(16U);
  engine.append(upstream);
  engine.append(downstream);

  // 1. Cold evaluation: executes both modifiers
  const PipelineState state1 = engine.evaluate(cell);
  EXPECT_EQ(upstream->executions(), 1U);
  EXPECT_EQ(downstream->executions(), 1U);
  EXPECT_EQ(state1.getAttribute<double>("downstream.val"), 10.0);
  EXPECT_EQ(engine.cacheStats().misses, 1U);
  EXPECT_EQ(engine.cacheStats().modifier_executions, 2U);

  // 2. Identical evaluation: full cache hit, zero executions
  const PipelineState state2 = engine.evaluate(cell);
  EXPECT_EQ(upstream->executions(), 1U);
  EXPECT_EQ(downstream->executions(), 1U);
  EXPECT_EQ(state2.getAttribute<double>("downstream.val"), 10.0);
  EXPECT_EQ(engine.cacheStats().hits, 1U);

  // 3. Tweak downstream parameter: hits upstream prefix cache, runs ONLY downstream!
  downstream->setValue(42.0);
  const PipelineState state3 = engine.evaluate(cell);
  EXPECT_EQ(upstream->executions(), 1U);
  EXPECT_EQ(downstream->executions(), 2U);
  EXPECT_EQ(state3.getAttribute<double>("upstream.val"), 1.0);
  EXPECT_EQ(state3.getAttribute<double>("downstream.val"), 42.0);
  EXPECT_EQ(engine.cacheStats().hits, 2U);
  EXPECT_EQ(engine.cacheStats().modifier_executions, 3U);

  // 4. Disable downstream modifier: hits upstream cache with zero executions
  downstream->setEnabled(false);
  const PipelineState state4 = engine.evaluate(cell);
  EXPECT_EQ(upstream->executions(), 1U);
  EXPECT_EQ(downstream->executions(), 2U);
  EXPECT_FALSE(state4.hasAttribute("downstream.val"));
  EXPECT_TRUE(state4.hasAttribute("upstream.val"));
}

TEST(PipelineEngineTests, CalculatorModifierAdaptersChainPtmCspAndGenericRdf) {
  const Cell cell = buildFccCuCell(3);
  PipelineEngine engine(16U);
  engine.append(std::make_shared<PTMModifier>());
  engine.append(std::make_shared<CSPModifier>());
  engine.append(std::make_shared<GenericCalculatorModifier>("RDF"));

  EvalContext ctx;
  ctx.analysis_settings.r_max = static_cast<real_t>(6.0);
  ctx.analysis_settings.r_bin_width = static_cast<real_t>(0.1);

  const PipelineState state = engine.evaluate(cell, ctx);
  EXPECT_TRUE(state.cell().properties().contains("ptm.structure_type"));
  EXPECT_TRUE(state.cell().properties().contains("csp"));
  EXPECT_EQ(state.getAttribute<std::int64_t>("ptm.fcc_count"), 108);
  EXPECT_FALSE(state.histograms().empty());
  EXPECT_EQ(engine.cacheStats().modifier_executions, 3U);

  // Second evaluation hits cache with zero extra executions
  (void)engine.evaluate(cell, ctx);
  EXPECT_EQ(engine.cacheStats().hits, 1U);
  EXPECT_EQ(engine.cacheStats().modifier_executions, 3U);
}

TEST(PipelineEngineTests, StackManagementAndLruCapacityEviction) {
  PipelineEngine engine(2U);
  const auto mod_a = std::make_shared<CountingAttributeModifier>("a", 1.0);
  const auto mod_b = std::make_shared<CountingAttributeModifier>("b", 2.0);
  const auto mod_c = std::make_shared<CountingAttributeModifier>("c", 3.0);

  engine.append(mod_a);
  engine.append(mod_c);
  engine.insert(1U, mod_b);
  ASSERT_EQ(engine.modifierCount(), 3U);
  EXPECT_EQ(engine.modifierAt(1U)->displayName(), "b");

  EXPECT_TRUE(engine.move(2U, 0U));
  EXPECT_EQ(engine.modifierAt(0U)->displayName(), "c");
  EXPECT_TRUE(engine.remove(0U));
  EXPECT_EQ(engine.modifierCount(), 2U);

  const Cell cell = buildFccCuCell(2);
  (void)engine.evaluate(cell);
  EXPECT_LE(engine.cacheStats().cached_entries, 2U);

  engine.clearCache();
  EXPECT_EQ(engine.cacheStats().cached_entries, 0U);
}
