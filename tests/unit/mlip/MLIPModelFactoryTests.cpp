/**
 * @file MLIPModelFactoryTests.cpp
 * @brief Unit tests for MLIPModelFactory backend detection, availability, and error handling.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "mlip/MLIPModelFactory.hpp"

#include <gtest/gtest.h>

#include <array>
#include <filesystem>
#include <fstream>
#include <string>

namespace correlation::mlip {
namespace {

TEST(MLIPModelFactoryTests, ParseBackendRecognizesAliasesAndRejectsUnknown) {
  EXPECT_EQ(MLIPModelFactory::parseBackend("auto").value(), MLIPBackend::Auto);
  EXPECT_EQ(MLIPModelFactory::parseBackend("").value(), MLIPBackend::Auto);
  EXPECT_EQ(MLIPModelFactory::parseBackend("ORB-v3").value(), MLIPBackend::OrbV3);
  EXPECT_EQ(MLIPModelFactory::parseBackend("orb").value(), MLIPBackend::OrbV3);
  EXPECT_EQ(MLIPModelFactory::parseBackend("MACE").value(), MLIPBackend::Mace);
  EXPECT_EQ(MLIPModelFactory::parseBackend("TorchGNN").value(), MLIPBackend::TorchGNN);
  EXPECT_EQ(MLIPModelFactory::parseBackend("torch").value(), MLIPBackend::TorchGNN);

  const auto bad = MLIPModelFactory::parseBackend("unknown-backend");
  EXPECT_FALSE(bad.has_value());
  EXPECT_NE(bad.error().find("Unknown MLIP backend"), std::string::npos);
}

TEST(MLIPModelFactoryTests, BackendNameReturnsCanonicalIdentifiers) {
  EXPECT_EQ(MLIPModelFactory::backendName(MLIPBackend::Auto), "auto");
  EXPECT_EQ(MLIPModelFactory::backendName(MLIPBackend::OrbV3), "orbv3");
  EXPECT_EQ(MLIPModelFactory::backendName(MLIPBackend::Mace), "mace");
  EXPECT_EQ(MLIPModelFactory::backendName(MLIPBackend::TorchGNN), "torchgnn");
}

TEST(MLIPModelFactoryTests, DetectBackendInspectsMagicHeaderAndExtensions) {
  EXPECT_EQ(MLIPModelFactory::detectBackend(""), MLIPBackend::OrbV3);
  EXPECT_EQ(MLIPModelFactory::detectBackend("weights/cellulose_ldos.bin"), MLIPBackend::OrbV3);
  EXPECT_EQ(MLIPModelFactory::detectBackend("potentials/mace-mp-0.model"), MLIPBackend::Mace);
  EXPECT_EQ(MLIPModelFactory::detectBackend("potentials/custom_gnn.pt"), MLIPBackend::TorchGNN);
  EXPECT_EQ(MLIPModelFactory::detectBackend("potentials/custom_gnn.PTH"), MLIPBackend::TorchGNN);

  // Magic header ("CORRORB3") takes precedence even if file extension is .pt
  const auto temp_path =
      std::filesystem::temp_directory_path() / "correlation_test_orb_magic_override.pt";
  {
    std::ofstream out(temp_path, std::ios::binary);
    const std::array<char, 8> magic{'C', 'O', 'R', 'R', 'O', 'R', 'B', '3'};
    out.write(magic.data(), static_cast<std::streamsize>(magic.size()));
  }
  EXPECT_EQ(MLIPModelFactory::detectBackend(temp_path.string()), MLIPBackend::OrbV3);
  std::error_code error_code;
  std::filesystem::remove(temp_path, error_code);
}

TEST(MLIPModelFactoryTests, BackendAvailabilityMatchesCompileFlags) {
  EXPECT_TRUE(MLIPModelFactory::isBackendAvailable(MLIPBackend::Auto));
  EXPECT_TRUE(MLIPModelFactory::isBackendAvailable(MLIPBackend::OrbV3));
  EXPECT_EQ(MLIPModelFactory::isBackendAvailable(MLIPBackend::Mace),
            MLIPModelFactory::hasLibTorch());
  EXPECT_EQ(MLIPModelFactory::isBackendAvailable(MLIPBackend::TorchGNN),
            MLIPModelFactory::hasLibTorch());
}

TEST(MLIPModelFactoryTests, CreateFailsFastForLibTorchOrMissingModel) {
  const MLIPModelConfig mace_cfg{
      .backend = MLIPBackend::Mace,
      .model_path = "/nonexistent/mace.model",
      .device = "cpu",
      .cutoff = static_cast<real_t>(5.0),
  };
  const auto mace_res = MLIPModelFactory::create(mace_cfg);
  ASSERT_FALSE(mace_res.has_value());
  if (!MLIPModelFactory::hasLibTorch()) {
    EXPECT_NE(mace_res.error().find("CORRELATION_ENABLE_LIBTORCH=ON"), std::string::npos);
  }

  const MLIPModelConfig orb_cfg{
      .backend = MLIPBackend::OrbV3,
      .model_path = "/nonexistent/orb_weights.bin",
      .device = "cpu",
      .cutoff = static_cast<real_t>(0.0),
  };
  const auto orb_res = MLIPModelFactory::create(orb_cfg);
  ASSERT_FALSE(orb_res.has_value());
  EXPECT_NE(orb_res.error().find("ORB-v3 model file not found"), std::string::npos);
}

} // namespace
} // namespace correlation::mlip
