/**
 * @file PpMetadataRegistryTests.cpp
 * @brief Unit tests for PpMetadataRegistry (QE SSSP, VASP variants, DMol3 basis/core).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "decks/PpMetadataRegistry.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>

namespace correlation::decks {
namespace {

core::Cell makeCellWithSpecies(const std::vector<std::string> &species) {
  core::Cell cell({static_cast<real_t>(5.0), static_cast<real_t>(5.0), static_cast<real_t>(5.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  double offset = 0.0;
  for (const auto &sym : species) {
    cell.addAtom(sym, {static_cast<real_t>(offset), static_cast<real_t>(0.0),
                       static_cast<real_t>(0.0)});
    offset += 1.5;
  }
  return cell;
}

TEST(PpMetadataRegistryTests, RecommendsMaxQeCutoffsAcrossSpecies) {
  const auto cell = makeCellWithSpecies({"Si", "O"});
  const auto eff = PpMetadataRegistry::recommendQeCutoffs(cell, QePseudoProfile::SsspEfficiency);
  EXPECT_DOUBLE_EQ(eff.ecutwfc_ry, 50.0);
  EXPECT_DOUBLE_EQ(eff.ecutrho_ry, 400.0);
  ASSERT_EQ(eff.species_entries.size(), 2U);
  EXPECT_FALSE(eff.species_entries[0].is_fallback);

  const auto prec = PpMetadataRegistry::recommendQeCutoffs(cell, QePseudoProfile::SsspPrecision);
  EXPECT_DOUBLE_EQ(prec.ecutwfc_ry, 75.0);
  EXPECT_DOUBLE_EQ(prec.ecutrho_ry, 600.0);
}

TEST(PpMetadataRegistryTests, UnlistedSpeciesUsesSafeFallback) {
  const auto entry = PpMetadataRegistry::lookupQePseudo("La", QePseudoProfile::SsspEfficiency);
  EXPECT_TRUE(entry.is_fallback);
  EXPECT_EQ(entry.filename, "La.UPF");
  EXPECT_DOUBLE_EQ(entry.ecutwfc_ry, 60.0);
}

TEST(PpMetadataRegistryTests, ChecksLocalQePseudoDirectory) {
  const auto temp_dir = std::filesystem::temp_directory_path() / "corr_pp_registry_test";
  std::filesystem::create_directories(temp_dir);

  const auto si_entry = PpMetadataRegistry::lookupQePseudo("Si", QePseudoProfile::SsspEfficiency);
  {
    std::ofstream out(temp_dir / si_entry.filename);
    out << "<UPF version=\"2.0.1\"/>\n";
  }

  const auto cell = makeCellWithSpecies({"Si", "O"});
  const auto check = PpMetadataRegistry::checkQePseudoFiles(cell, temp_dir);
  EXPECT_FALSE(check.allFound());
  EXPECT_EQ(check.found_files.size(), 1U);
  EXPECT_EQ(check.missing_files.size(), 1U);

  std::filesystem::remove_all(temp_dir);
}

TEST(PpMetadataRegistryTests, VaspAndDmolRecommendations) {
  EXPECT_EQ(PpMetadataRegistry::recommendedVaspVariant("Fe"), "Fe_pv");
  EXPECT_EQ(PpMetadataRegistry::recommendedVaspVariant("Si"), "Si");

  EXPECT_TRUE(PpMetadataRegistry::isValidDmolBasis("DNP"));
  EXPECT_FALSE(PpMetadataRegistry::isValidDmolBasis("invalid_basis"));
  EXPECT_TRUE(PpMetadataRegistry::isValidDmolCoreTreatment("dspp"));
  EXPECT_FALSE(PpMetadataRegistry::isValidDmolCoreTreatment("bad_core"));

  EXPECT_EQ(PpMetadataRegistry::recommendDmolCoreTreatment(makeCellWithSpecies({"Si", "O"})),
            "all");
  EXPECT_EQ(PpMetadataRegistry::recommendDmolCoreTreatment(makeCellWithSpecies({"Pd", "Si"})),
            "dspp");
}

} // namespace
} // namespace correlation::decks
