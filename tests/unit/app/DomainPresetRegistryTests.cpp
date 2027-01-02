/**
 * @file DomainPresetRegistryTests.cpp
 * @brief Unit tests for DomainPresetRegistry material templates and option application.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/services/DomainPresetRegistry.hpp"

#include <gtest/gtest.h>

#include <string>
#include <vector>

using namespace correlation::app;

TEST(DomainPresetRegistryTests, ReturnsAllEightDomainPresets) {
  const auto &presets = DomainPresetRegistry::getPresets();
  ASSERT_EQ(presets.size(), 8);

  EXPECT_EQ(presets[0].id, DomainPresetId::SilicateBorateGlasses);
  EXPECT_EQ(presets[0].name, "Silicate & Borate Oxide Glasses");
  EXPECT_EQ(presets[0].badge_text, "Oxide Glass");

  EXPECT_EQ(presets[1].id, DomainPresetId::AqueousMolecularLiquids);
  EXPECT_EQ(presets[1].name, "Aqueous & Molecular Liquids");
  EXPECT_EQ(presets[1].badge_text, "Aqueous Liquid");

  EXPECT_EQ(presets[2].id, DomainPresetId::MoltenSaltsIonicLiquids);
  EXPECT_EQ(presets[2].name, "Molten Salts & Ionic Liquids");
  EXPECT_EQ(presets[2].badge_text, "Molten Salt");

  EXPECT_EQ(presets[3].id, DomainPresetId::MetallicGlassesHEAs);
  EXPECT_EQ(presets[3].name, "Metallic Glasses & High-Entropy Alloys");
  EXPECT_EQ(presets[3].badge_text, "Metallic Glass / HEA");

  EXPECT_EQ(presets[4].id, DomainPresetId::LiquidMetalsSemiconductors);
  EXPECT_EQ(presets[4].name, "Liquid Metals & Semiconductors");
  EXPECT_EQ(presets[4].badge_text, "Liquid Metal");

  EXPECT_EQ(presets[5].id, DomainPresetId::CrystallineSolids);
  EXPECT_EQ(presets[5].name, "Crystalline Solids & Semiconductors");
  EXPECT_EQ(presets[5].badge_text, "Crystalline");

  EXPECT_EQ(presets[6].id, DomainPresetId::ChalcogenideCovalentGlasses);
  EXPECT_EQ(presets[6].name, "Chalcogenide & Covalent Glasses");
  EXPECT_EQ(presets[6].badge_text, "Chalcogenide");

  EXPECT_EQ(presets[7].id, DomainPresetId::PolymersSoftMatter);
  EXPECT_EQ(presets[7].name, "Polymers & Soft Matter");
  EXPECT_EQ(presets[7].badge_text, "Polymer / Soft");
}

TEST(DomainPresetRegistryTests, FindsPresetById) {
  const auto *preset = DomainPresetRegistry::getPreset(DomainPresetId::SilicateBorateGlasses);
  ASSERT_NE(preset, nullptr);
  EXPECT_EQ(preset->name, "Silicate & Borate Oxide Glasses");

  const auto *invalid = DomainPresetRegistry::getPreset(DomainPresetId::Invalid);
  EXPECT_EQ(invalid, nullptr);
}

TEST(DomainPresetRegistryTests, AppliesSilicatePresetToOptions) {
  ProgramOptions opts;
  const bool applied =
      DomainPresetRegistry::applyPreset(DomainPresetId::SilicateBorateGlasses, opts);
  EXPECT_TRUE(applied);

  EXPECT_NEAR(opts.r_max, 20.0, 1e-4);
  EXPECT_NEAR(opts.r_int_max, 12.0, 1e-4);
  EXPECT_NEAR(opts.r_bin_width, 0.02, 1e-4);
  EXPECT_NEAR(opts.q_max, 20.0, 1e-4);
  EXPECT_NEAR(opts.q_bin_width, 0.02, 1e-4);
  EXPECT_NEAR(opts.angle_bin_width, 0.25, 1e-4);
  EXPECT_EQ(opts.max_ring_size, 12);
  EXPECT_EQ(opts.material_type, 0);

  EXPECT_TRUE(opts.active_calculators.at("RDF"));
  EXPECT_TRUE(opts.active_calculators.at("PAD"));
  EXPECT_TRUE(opts.active_calculators.at("RD"));
  EXPECT_TRUE(opts.active_calculators.at("CN"));
  EXPECT_TRUE(opts.active_calculators.at("S(Q)"));
}

TEST(DomainPresetRegistryTests, AppliesAqueousPresetToOptions) {
  ProgramOptions opts;
  const bool applied =
      DomainPresetRegistry::applyPreset(DomainPresetId::AqueousMolecularLiquids, opts);
  EXPECT_TRUE(applied);

  EXPECT_NEAR(opts.r_max, 14.0, 1e-4);
  EXPECT_NEAR(opts.r_int_max, 12.0, 1e-4);
  EXPECT_NEAR(opts.r_bin_width, 0.025, 1e-4);
  EXPECT_NEAR(opts.q_max, 20.0, 1e-4);
  EXPECT_NEAR(opts.smoothing_sigma, 0.10, 1e-4);
  EXPECT_EQ(opts.material_type, 1);
  EXPECT_TRUE(opts.active_calculators.at("RDF"));
  EXPECT_TRUE(opts.active_calculators.at("Hydrogen Bond"));
  EXPECT_TRUE(opts.active_calculators.at("MSD"));
  EXPECT_TRUE(opts.active_calculators.at("VACF"));
  EXPECT_TRUE(opts.active_calculators.at("VDOS"));
}

TEST(DomainPresetRegistryTests, AppliesMoltenSaltsPresetToOptions) {
  ProgramOptions opts;
  const bool applied =
      DomainPresetRegistry::applyPreset(DomainPresetId::MoltenSaltsIonicLiquids, opts);
  EXPECT_TRUE(applied);

  EXPECT_NEAR(opts.r_max, 16.0, 1e-4);
  EXPECT_NEAR(opts.r_int_max, 14.0, 1e-4);
  EXPECT_NEAR(opts.r_bin_width, 0.05, 1e-4);
  EXPECT_NEAR(opts.q_max, 20.0, 1e-4);
  EXPECT_EQ(opts.material_type, 1);
  EXPECT_TRUE(opts.active_calculators.at("RDF"));
  EXPECT_TRUE(opts.active_calculators.at("CN"));
  EXPECT_TRUE(opts.active_calculators.at("MSD"));
  EXPECT_TRUE(opts.active_calculators.at("S(Q)"));
  EXPECT_TRUE(opts.active_calculators.at("VACF"));
  EXPECT_TRUE(opts.active_calculators.at("VDOS"));
}

TEST(DomainPresetRegistryTests, AppliesMetallicGlassesPresetToOptions) {
  ProgramOptions opts;
  const bool applied = DomainPresetRegistry::applyPreset(DomainPresetId::MetallicGlassesHEAs, opts);
  EXPECT_TRUE(applied);

  EXPECT_NEAR(opts.r_max, 20.0, 1e-4);
  EXPECT_NEAR(opts.r_int_max, 12.0, 1e-4);
  EXPECT_NEAR(opts.r_bin_width, 0.02, 1e-4);
  EXPECT_EQ(opts.material_type, 0);
  EXPECT_TRUE(opts.active_calculators.at("Voronoi"));
  EXPECT_TRUE(opts.active_calculators.at("CNA"));
  EXPECT_TRUE(opts.active_calculators.at("Local Entropy"));
  EXPECT_TRUE(opts.active_calculators.at("RDF"));
}

TEST(DomainPresetRegistryTests, AppliesNewDomainPresetsToOptions) {
  ProgramOptions opts;

  ASSERT_TRUE(
      DomainPresetRegistry::applyPreset(DomainPresetId::LiquidMetalsSemiconductors, opts));
  EXPECT_EQ(opts.material_type, 1);
  EXPECT_NEAR(opts.r_max, 16.0, 1e-4);
  EXPECT_NEAR(opts.r_int_max, 14.0, 1e-4);
  EXPECT_NEAR(opts.r_bin_width, 0.05, 1e-4);
  EXPECT_NEAR(opts.lef_cutoff, 6.0, 1e-4);
  EXPECT_TRUE(opts.active_calculators.at("VDOS"));
  EXPECT_TRUE(opts.active_calculators.at("Local Entropy"));

  ASSERT_TRUE(DomainPresetRegistry::applyPreset(DomainPresetId::CrystallineSolids, opts));
  EXPECT_EQ(opts.material_type, 2);
  EXPECT_NEAR(opts.r_max, 20.0, 1e-4);
  EXPECT_NEAR(opts.r_int_max, 15.0, 1e-4);
  EXPECT_NEAR(opts.r_bin_width, 0.002, 1e-5);
  EXPECT_NEAR(opts.xrd_params.bin_width, 0.05, 1e-4);
  EXPECT_TRUE(opts.active_calculators.at("XRD"));
  EXPECT_TRUE(opts.active_calculators.at("Steinhardt"));

  ASSERT_TRUE(
      DomainPresetRegistry::applyPreset(DomainPresetId::ChalcogenideCovalentGlasses, opts));
  EXPECT_EQ(opts.material_type, 0);
  EXPECT_NEAR(opts.r_max, 16.0, 1e-4);
  EXPECT_TRUE(opts.active_calculators.at("RD"));

  ASSERT_TRUE(DomainPresetRegistry::applyPreset(DomainPresetId::PolymersSoftMatter, opts));
  EXPECT_EQ(opts.material_type, 1);
  EXPECT_NEAR(opts.dihedral_bin_width, 1.0, 1e-4);
  EXPECT_TRUE(opts.active_calculators.at("Dihedral"));
}

TEST(DomainPresetRegistryTests, ReturnsFalseOnInvalidPresetId) {
  ProgramOptions opts;
  const bool applied = DomainPresetRegistry::applyPreset(DomainPresetId::Invalid, opts);
  EXPECT_FALSE(applied);
}

TEST(DomainPresetRegistryTests, SuggestsPresetFromComposition) {
  struct SuggestCase {
    std::vector<std::string> elements;
    DomainPresetId expected;
  };
  const std::vector<SuggestCase> cases = {
      {.elements = {"H", "O"}, .expected = DomainPresetId::AqueousMolecularLiquids},
      {.elements = {"Si", "O"}, .expected = DomainPresetId::SilicateBorateGlasses},
      {.elements = {"Na", "Cl"}, .expected = DomainPresetId::MoltenSaltsIonicLiquids},
      {.elements = {"Pd", "Si"}, .expected = DomainPresetId::MetallicGlassesHEAs},
      {.elements = {"Ge", "Sb", "Te"}, .expected = DomainPresetId::ChalcogenideCovalentGlasses},
      {.elements = {"C", "H"}, .expected = DomainPresetId::PolymersSoftMatter},
      {.elements = {"Si"}, .expected = DomainPresetId::CrystallineSolids},
      {.elements = {"Ar"}, .expected = DomainPresetId::Invalid},
      {.elements = {}, .expected = DomainPresetId::Invalid},
  };
  for (const auto &[elements, expected] : cases) {
    EXPECT_EQ(DomainPresetRegistry::suggestPreset(elements), expected);
  }
}

TEST(DomainPresetRegistryTests, ClampRadialCutoffsRespectsCellAndRegime) {
  // Small 12 Å periodic box: liquid clamped to 6.0 Å, r_int_max <= r_max
  const auto [liq_r, liq_int] = AppDefaults::clampRadialCutoffs(
      static_cast<real_t>(16.0), static_cast<real_t>(14.0), 1,
      {static_cast<real_t>(12.0), static_cast<real_t>(12.0), static_cast<real_t>(12.0)});
  EXPECT_NEAR(liq_r, 6.0, 1e-4);
  EXPECT_NEAR(liq_int, 6.0, 1e-4);

  // Large 40 Å periodic box: liquid stays at regime default 16.0 / 14.0
  const auto [big_r, big_int] = AppDefaults::clampRadialCutoffs(
      static_cast<real_t>(16.0), static_cast<real_t>(14.0), 1,
      {static_cast<real_t>(40.0), static_cast<real_t>(40.0), static_cast<real_t>(40.0)});
  EXPECT_NEAR(big_r, 16.0, 1e-4);
  EXPECT_NEAR(big_int, 14.0, 1e-4);

  // Crystalline regime: never clamped by box size
  const auto [crys_r, crys_int] = AppDefaults::clampRadialCutoffs(
      static_cast<real_t>(20.0), static_cast<real_t>(15.0), 2,
      {static_cast<real_t>(5.43), static_cast<real_t>(5.43), static_cast<real_t>(5.43)});
  EXPECT_NEAR(crys_r, 20.0, 1e-4);
  EXPECT_NEAR(crys_int, 15.0, 1e-4);

  // Non-PBC / degenerate cell (0 widths): no clamping on r_max, r_int_max still <= r_max
  const auto [nopbc_r, nopbc_int] = AppDefaults::clampRadialCutoffs(
      static_cast<real_t>(16.0), static_cast<real_t>(18.0), 0,
      {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  EXPECT_NEAR(nopbc_r, 16.0, 1e-4);
  EXPECT_NEAR(nopbc_int, 16.0, 1e-4);
}
