/**
 * @file Structure3DControllerPhaseSearchTests.cpp
 * @brief Unit tests for Phase Search and Steinhardt Halo Visualization in Structure3DController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/core/AppOptions.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "core/Cell.hpp"

#include "../../CrystalTestHelper.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <optional>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#define NOMINMAX
#include <Windows.h>

using correlation::real_t;
#endif

namespace correlation::app {
namespace {

class Structure3DControllerPhaseSearchTests : public ::testing::Test {
public:
  [[nodiscard]] AppWindow &window() {
    if (!window_.has_value()) {
      throw std::runtime_error("Window is not initialized");
    }
    return **window_;
  }

protected:
  void SetUp() override {
#ifndef _WIN32
    setenv("SLINT_BACKEND", "software", 1);
#else
    _putenv_s("SLINT_BACKEND", "software");
#endif
    window_.emplace(AppWindow::create());
  }

private:
  std::optional<slint::ComponentHandle<AppWindow>> window_;
};

TEST_F(Structure3DControllerPhaseSearchTests, DefaultPhaseSearchSettings) {
  const ProgramOptions options;
  const Structure3DController controller(window(), options);

  EXPECT_FALSE(controller.isPhaseSearchEnabled());
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::Q6Bar);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::Custom);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.52F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.62F);
  EXPECT_EQ(controller.phaseColormap(), plotters::ColormapType::Viridis);
  EXPECT_NEAR(controller.phaseHaloIntensity(), 0.85F, 1e-4F);
  EXPECT_NEAR(controller.phaseHaloRadiusRatio(), 2.70F, 1e-4F);
  EXPECT_FALSE(controller.isPhaseDimNonMatching());
}

TEST_F(Structure3DControllerPhaseSearchTests, CrystalPresetApplication) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  // Apply FCC preset
  controller.setCrystalPreset(CrystalPreset::FCC);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::FCC);
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::Q6Bar);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.52F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.62F);

  // Apply Liquid preset
  controller.setCrystalPreset(CrystalPreset::Liquid);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::Liquid);
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::Q6Bar);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.06F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.22F);

  // Apply AmorphousGlass preset (1D)
  controller.setCrystalPreset(CrystalPreset::AmorphousGlass);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::AmorphousGlass);
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::LocalEntropy);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), -5.5F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), -3.5F);

  // Apply AmorphousNetwork preset (1D)
  controller.setCrystalPreset(CrystalPreset::AmorphousNetwork);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::AmorphousNetwork);
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::QTet);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.75F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.95F);

  // Apply Icosahedral preset
  controller.setCrystalPreset(CrystalPreset::Icosahedral);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::Icosahedral);
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::W6Hat);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), -0.18F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), -0.15F);

  // Manual threshold adjustment resets preset mode to Custom
  controller.setPhaseThresholds(0.30F, 0.70F);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::Custom);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.30F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.70F);

  // 2D mode preset application
  controller.setPhase2DMode(true);
  controller.setCrystalPreset(CrystalPreset::Liquid);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::Liquid);
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::Q6Bar);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.06F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.22F);
  EXPECT_EQ(controller.phaseDescriptorY(), PhaseDescriptor::LocalEntropy);
  EXPECT_FLOAT_EQ(controller.phaseMinThresholdY(), -3.5F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThresholdY(), -1.5F);

  controller.setCrystalPreset(CrystalPreset::AmorphousGlass);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::AmorphousGlass);
  EXPECT_EQ(controller.phaseDescriptor(), PhaseDescriptor::Q6Bar);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.10F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.26F);
  EXPECT_EQ(controller.phaseDescriptorY(), PhaseDescriptor::LocalEntropy);
  EXPECT_FLOAT_EQ(controller.phaseMinThresholdY(), -5.5F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThresholdY(), -3.5F);

  controller.setPhaseThresholds2D(0.10F, 0.40F, -5.0F, -2.0F);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::Custom);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.10F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.40F);
  EXPECT_FLOAT_EQ(controller.phaseMinThresholdY(), -5.0F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThresholdY(), -2.0F);
}

TEST_F(Structure3DControllerPhaseSearchTests, ColormapAndIntensityConfiguration) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  controller.setPhaseColormap(plotters::ColormapType::Plasma);
  EXPECT_EQ(controller.phaseColormap(), plotters::ColormapType::Plasma);

  controller.setPhaseColormap(plotters::ColormapType::Turbo);
  EXPECT_EQ(controller.phaseColormap(), plotters::ColormapType::Turbo);

  controller.setPhaseHaloIntensity(0.5F);
  EXPECT_FLOAT_EQ(controller.phaseHaloIntensity(), 0.5F);

  controller.setPhaseHaloRadiusRatio(3.8F);
  EXPECT_FLOAT_EQ(controller.phaseHaloRadiusRatio(), 3.8F);

  controller.setAtomScale(0.75F);
  EXPECT_FLOAT_EQ(controller.atomScale(), 0.75F);
  EXPECT_FLOAT_EQ(window().global<Structure3DState>().get_structure_3d_atom_scale(), 0.75F);
}

TEST_F(Structure3DControllerPhaseSearchTests, LargeCellAdaptiveHaloRadiusBoostAndAtomScale) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  // 8x8x8 FCC cell of Cu (a = 3.61 * 8 = 28.88 A, diagonal ~50.0 A > 40.0 A threshold)
  const auto large_cell =
      testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 8, 8, 8);
  controller.setCell(large_cell);
  controller.setAtomScale(0.60F);
  ASSERT_NE(controller.scene(), nullptr);
  ASSERT_FALSE(controller.scene()->atoms().empty());

  const auto &first_atom = controller.scene()->atoms().front();
  EXPECT_NEAR(first_atom.radius, first_atom.covalent_radius * 0.60F, 1e-4F);

  controller.setCrystalPreset(CrystalPreset::FCC);
  controller.setPhaseHaloRadiusRatio(2.5F);
  controller.setPhaseSearchEnabled(true);
  static_cast<void>(controller.getOrComputeSteinhardt(0));
  controller.setPhaseThresholds(0.46F, 0.58F);

  // Large cell diagonal > 40 A receives an adaptive halo radius boost > 1.0x
  EXPECT_GT(controller.scene()->atoms().front().halo_radius_ratio, 2.5F);
}

void assertFCCQ6BarValues(const std::vector<real_t> &q6_bar) {
  ASSERT_FALSE(q6_bar.empty());
  for (const auto val : q6_bar) {
    EXPECT_NEAR(val, 0.575, 0.05);
  }
}

TEST_F(Structure3DControllerPhaseSearchTests, SteinhardtEvaluationAndLRUCacheOnFCCCell) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  // Setup FCC cell
  const auto cell = testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 2, 2, 2);
  controller.setCell(cell);
  ASSERT_NE(controller.scene(), nullptr);
  EXPECT_GT(controller.scene()->atoms().size(), 0UL);

  // Initial cache state
  EXPECT_FALSE(controller.lruCache().contains(0));

  // Compute / get Steinhardt order parameters
  const auto params = controller.getOrComputeSteinhardt(0);
  ASSERT_NE(params, nullptr);
  EXPECT_EQ(params->Q6_bar.size(), cell.atoms().size());
  EXPECT_TRUE(controller.lruCache().contains(0));

  // For ideal FCC, Q6_bar is ~0.575, matching FCC preset [0.46, 0.58]
  assertFCCQ6BarValues(params->Q6_bar);

  // Second call must be a cache hit returning identical pointer
  const auto cached_params = controller.getOrComputeSteinhardt(0);
  EXPECT_EQ(params.get(), cached_params.get());
}

void assertAtomsHaveActiveHalos(const std::vector<render3d::AtomInstance> &atoms) {
  ASSERT_FALSE(atoms.empty());
  for (const auto &atom : atoms) {
    EXPECT_GT(atom.halo_color.a, 0);
    EXPECT_FLOAT_EQ(atom.dim_factor, 1.0F);
  }
}

void assertAtomsHaveNoHalos(const std::vector<render3d::AtomInstance> &atoms, float expected_dim) {
  ASSERT_FALSE(atoms.empty());
  for (const auto &atom : atoms) {
    EXPECT_EQ(atom.halo_color.a, 0);
    EXPECT_FLOAT_EQ(atom.dim_factor, expected_dim);
  }
}

TEST_F(Structure3DControllerPhaseSearchTests, PhaseHalosAndDimmingOnScene) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell = testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 1, 1, 1);
  controller.setCell(cell);
  controller.setCrystalPreset(CrystalPreset::FCC);

  // Enable phase search
  controller.setPhaseSearchEnabled(true);
  EXPECT_TRUE(controller.isPhaseSearchEnabled());

  // Force synchronous computation to apply visuals to scene
  static_cast<void>(controller.getOrComputeSteinhardt(0));
  controller.setPhaseThresholds(0.46F, 0.58F);
  assertAtomsHaveActiveHalos(controller.scene()->atoms());

  // If we set thresholds outside the FCC range (e.g. [0.10, 0.20]), halos are removed
  controller.setPhaseThresholds(0.10F, 0.20F);
  assertAtomsHaveNoHalos(controller.scene()->atoms(), 1.0F);

  // If dim_non_matching is enabled, non-matching atoms should have dim_factor = 0.3F
  controller.setPhaseDimNonMatching(true);
  EXPECT_TRUE(controller.isPhaseDimNonMatching());
  assertAtomsHaveNoHalos(controller.scene()->atoms(), 0.3F);

  // Disabling phase search restores dim_factor = 1.0F and halo_color.a = 0
  controller.setPhaseSearchEnabled(false);
  assertAtomsHaveNoHalos(controller.scene()->atoms(), 1.0F);
}

TEST_F(Structure3DControllerPhaseSearchTests, TelemetryHistogramGeneration) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell = testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 2, 2, 2);
  controller.setCell(cell);
  controller.setCrystalPreset(CrystalPreset::FCC);
  controller.setPhaseSearchEnabled(true);

  // Compute Steinhardt parameters and refresh histogram
  static_cast<void>(controller.getOrComputeSteinhardt(0));
  controller.setPhaseThresholds(0.46F, 0.58F);

  const auto hist = controller.phaseHistogram();
  EXPECT_EQ(hist.counts.size(), 50UL);
  EXPECT_EQ(hist.bin_centers.size(), 50UL);
  EXPECT_EQ(hist.total_atom_count, cell.atoms().size());
  EXPECT_GT(hist.matching_atom_count, 0UL);
  EXPECT_LE(hist.matching_atom_count, hist.total_atom_count);
}

TEST_F(Structure3DControllerPhaseSearchTests, SlintWindowBindingSynchronization) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  controller.setPhaseSearchEnabled(true);
  controller.setCrystalPreset(CrystalPreset::FCC);
  controller.setPhaseHaloIntensity(0.92F);
  controller.setPhaseHaloRadiusRatio(1.65F);
  controller.setPhaseDimNonMatching(true);

  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_phase_enabled());
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_phase_preset(),
            static_cast<int>(CrystalPreset::FCC));
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_phase_descriptor(),
            static_cast<int>(PhaseDescriptor::Q6Bar));
  EXPECT_FLOAT_EQ(window().global<Structure3DState>().get_structure_3d_phase_min_threshold(),
                  0.52F);
  EXPECT_FLOAT_EQ(window().global<Structure3DState>().get_structure_3d_phase_max_threshold(),
                  0.62F);
  EXPECT_NEAR(window().global<Structure3DState>().get_structure_3d_phase_halo_intensity(), 0.92F,
              1e-4F);
  EXPECT_NEAR(window().global<Structure3DState>().get_structure_3d_phase_halo_radius_ratio(), 1.65F,
              1e-4F);
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_phase_dim_non_matching());
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_phase_descriptor_name(), "q̄₆");
}

TEST_F(Structure3DControllerPhaseSearchTests, Phase2DModeAndThresholdConfiguration) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  EXPECT_FALSE(controller.isPhase2DMode());
  EXPECT_EQ(controller.phaseDescriptorY(), PhaseDescriptor::Q4Bar);

  controller.setPhase2DMode(true);
  EXPECT_TRUE(controller.isPhase2DMode());
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_phase_is_2d_mode());

  controller.setPhaseDescriptorY(PhaseDescriptor::QTet);
  EXPECT_EQ(controller.phaseDescriptorY(), PhaseDescriptor::QTet);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_phase_descriptor_y(),
            static_cast<int>(PhaseDescriptor::QTet));
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_phase_descriptor_name_y(),
            "q_tet (Tetrahedral)");

  controller.setPhaseThresholds2D(0.40F, 0.60F, 0.20F, 0.80F);
  EXPECT_FLOAT_EQ(controller.phaseMinThreshold(), 0.40F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThreshold(), 0.60F);
  EXPECT_FLOAT_EQ(controller.phaseMinThresholdY(), 0.20F);
  EXPECT_FLOAT_EQ(controller.phaseMaxThresholdY(), 0.80F);
  EXPECT_FLOAT_EQ(window().global<Structure3DState>().get_structure_3d_phase_min_threshold_y(),
                  0.20F);
  EXPECT_FLOAT_EQ(window().global<Structure3DState>().get_structure_3d_phase_max_threshold_y(),
                  0.80F);
}

void verifyCrystalMarkersQ6Q4(const std::vector<CrystalMarkerData> &markers) {
  EXPECT_FALSE(markers.empty());
  float fcc_x_ratio = -1.0F;
  for (const auto &marker : markers) {
    if (marker.label == "FCC") {
      fcc_x_ratio = marker.x_ratio;
    }
  }
  EXPECT_GT(fcc_x_ratio, 0.5F);
  EXPECT_LT(fcc_x_ratio, 0.85F);
}

void assertMarkerCoordinates(const std::vector<CrystalMarkerData> &markers, std::string_view label,
                             float expected_x, float expected_y) {
  const auto marker_iter = std::ranges::find_if(
      markers, [label](const auto &marker_item) { return marker_item.label == label; });
  ASSERT_NE(marker_iter, markers.end());
  EXPECT_NEAR(marker_iter->x_ratio, expected_x, 1e-3F);
  EXPECT_NEAR(marker_iter->y_ratio, expected_y, 1e-3F);
}

void assertAreaMarker(const std::vector<CrystalMarkerData> &markers, std::string_view label,
                      float expected_x, float expected_y, float min_width, float min_height) {
  const auto marker_iter = std::ranges::find_if(
      markers, [label](const auto &marker_item) { return marker_item.label == label; });
  ASSERT_NE(marker_iter, markers.end());
  EXPECT_TRUE(marker_iter->is_area);
  EXPECT_GE(marker_iter->width_ratio, min_width);
  EXPECT_GE(marker_iter->height_ratio, min_height);
  EXPECT_NEAR(marker_iter->x_ratio, expected_x, 1e-3F);
  EXPECT_NEAR(marker_iter->y_ratio, expected_y, 1e-3F);
}

void verifyPresetEnclosesMarker(CrystalPreset preset, std::string_view label) {
  const auto config = getPresetConfig(preset);
  const auto [domain_min_x, domain_max_x] = getDescriptorDomain(config.descriptor_2d_x);
  const auto [domain_min_y, domain_max_y] = getDescriptorDomain(config.descriptor_2d_y);

  const auto markers = getCrystalReferenceMarkers(config.descriptor_2d_x, config.descriptor_2d_y);
  const auto marker_iter = std::ranges::find_if(
      markers, [label](const auto &marker_item) { return marker_item.label == label; });
  ASSERT_NE(marker_iter, markers.end());

  const float marker_x = domain_min_x + marker_iter->x_ratio * (domain_max_x - domain_min_x);
  const float marker_y = domain_max_y - marker_iter->y_ratio * (domain_max_y - domain_min_y);

  EXPECT_GE(marker_x, config.min_threshold_2d_x);
  EXPECT_LE(marker_x, config.max_threshold_2d_x);
  EXPECT_GE(marker_y, config.min_threshold_2d_y);
  EXPECT_LE(marker_y, config.max_threshold_2d_y);
}

void verifyHeatmapPngExport(Structure3DController &controller) {
  const auto test_png = std::filesystem::temp_directory_path() / "test_heatmap_export.png";
  std::error_code error_code;
  std::filesystem::remove(test_png, error_code);

  const bool exported = controller.exportHeatmapPng(test_png.string());
  EXPECT_TRUE(exported);

  std::ifstream check_file(test_png, std::ios::binary | std::ios::ate);
  ASSERT_TRUE(check_file.is_open());
  EXPECT_GT(check_file.tellg(), 0);
  check_file.close();
  EXPECT_TRUE(std::filesystem::remove(test_png, error_code));
}

TEST_F(Structure3DControllerPhaseSearchTests, PhaseHeatmap2DAndPngExport) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell = testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 2, 2, 2);
  controller.setCell(cell);
  controller.setPhaseSearchEnabled(true);
  controller.setPhase2DMode(true);
  controller.setPhaseDescriptor(PhaseDescriptor::Q6Bar);
  controller.setPhaseDescriptorY(PhaseDescriptor::Q4Bar);

  // Compute descriptors and 2D heatmap
  static_cast<void>(controller.getOrComputeSteinhardt(0));
  controller.setPhaseThresholds2D(0.45F, 0.60F, 0.10F, 0.25F);

  const auto heatmap = controller.phaseHeatmap();
  EXPECT_EQ(heatmap.counts.size(), PhaseHeatmap2D::K_GRID_SIZE * PhaseHeatmap2D::K_GRID_SIZE);
  EXPECT_EQ(heatmap.total_atom_count, cell.atoms().size());
  EXPECT_GT(heatmap.matching_atom_count, 0UL);
  EXPECT_LE(heatmap.matching_atom_count, heatmap.total_atom_count);

  const auto markers = getCrystalReferenceMarkers(PhaseDescriptor::Q6Bar, PhaseDescriptor::Q4Bar);
  verifyCrystalMarkersQ6Q4(markers);
  verifyHeatmapPngExport(controller);
}

TEST_F(Structure3DControllerPhaseSearchTests, SetPhaseDescriptorYResetsPresetToCustom) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  controller.setCrystalPreset(CrystalPreset::FCC);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::FCC);

  // Changing Y descriptor must reset preset to Custom
  controller.setPhaseDescriptorY(PhaseDescriptor::W6Hat);
  EXPECT_EQ(controller.crystalPreset(), CrystalPreset::Custom);
  EXPECT_EQ(controller.phaseDescriptorY(), PhaseDescriptor::W6Hat);
}

TEST_F(Structure3DControllerPhaseSearchTests, CrystalPreset2DConfigurationConsistency) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  // Configure FCC preset while in 1D mode
  controller.setPhase2DMode(false);
  controller.setCrystalPreset(CrystalPreset::FCC);

  // Switch to 2D mode, verify Y descriptor and bounds were calibrated by the preset
  controller.setPhase2DMode(true);
  const auto settings = controller.phaseSearchSettings();
  EXPECT_EQ(settings.descriptor, PhaseDescriptor::Q6Bar);
  EXPECT_EQ(settings.descriptor_y, PhaseDescriptor::Q4Bar);
  EXPECT_FLOAT_EQ(settings.min_threshold_y, 0.14F);
  EXPECT_FLOAT_EQ(settings.max_threshold_y, 0.24F);
}

TEST_F(Structure3DControllerPhaseSearchTests, OffThreadSetCellAndTrajectorySafety) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell = testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 1, 1, 1);

  // Call setCell from a background thread
  {
    const std::jthread bg_thread([&controller, &cell] { controller.setCell(cell); });
  }

  // Pump Slint event loop to process queued property mutations
  slint::invoke_from_event_loop([] { slint::quit_event_loop(); });
  slint::run_event_loop();

  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_total_frames(), 1);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 0);
}

TEST_F(Structure3DControllerPhaseSearchTests,
       ExtendedCrystalReferenceMarkersDiamondAndSimpleCubic) {
  const auto markers_q6_q4 =
      getCrystalReferenceMarkers(PhaseDescriptor::Q6Bar, PhaseDescriptor::Q4Bar);
  assertMarkerCoordinates(markers_q6_q4, "Dia", 0.698F, 0.492F);
  assertMarkerCoordinates(markers_q6_q4, "SC", 0.393F, 0.260F);
  assertMarkerCoordinates(markers_q6_q4, "HD", 0.494F, 0.856F);

  const auto markers_qtet_q6 =
      getCrystalReferenceMarkers(PhaseDescriptor::QTet, PhaseDescriptor::Q6Bar);
  assertMarkerCoordinates(markers_qtet_q6, "Dia", 0.868F, 0.302F);
}

TEST_F(Structure3DControllerPhaseSearchTests, GlassAndDisorderedPhaseRegionMarkers) {
  const auto markers_qtet_s2 =
      getCrystalReferenceMarkers(PhaseDescriptor::QTet, PhaseDescriptor::LocalEntropy);
  EXPECT_EQ(markers_qtet_s2.size(), 4UL);

  assertAreaMarker(markers_qtet_s2, "LDA", 0.807F, 0.540F, 0.12F, 0.17F);
  assertAreaMarker(markers_qtet_s2, "HDA", 0.679F, 0.444F, 0.12F, 0.15F);
  assertAreaMarker(markers_qtet_s2, "Liq", 0.593F, 0.286F, 0.18F, 0.17F);

  const auto markers_s2_qtet =
      getCrystalReferenceMarkers(PhaseDescriptor::LocalEntropy, PhaseDescriptor::QTet);
  EXPECT_EQ(markers_s2_qtet.size(), 4UL);
}

TEST_F(Structure3DControllerPhaseSearchTests, PresetBoxesEncloseCanonicalMarkers) {
  verifyPresetEnclosesMarker(CrystalPreset::FCC, "FCC");
  verifyPresetEnclosesMarker(CrystalPreset::BCC, "BCC");
  verifyPresetEnclosesMarker(CrystalPreset::HCP, "HCP");
  verifyPresetEnclosesMarker(CrystalPreset::Liquid, "Liq");
  verifyPresetEnclosesMarker(CrystalPreset::AmorphousGlass, "Gl");
  verifyPresetEnclosesMarker(CrystalPreset::Icosahedral, "Ico");
  verifyPresetEnclosesMarker(CrystalPreset::Diamond, "Dia");
}

void assertCachedFramesLightweight(const Structure3DController &controller,
                                   std::size_t expected_frames) {
  EXPECT_EQ(controller.lruCache().size(), expected_frames);
  for (std::size_t frame_idx = 0; frame_idx < expected_frames; ++frame_idx) {
    const auto desc = controller.lruCache().peek(frame_idx);
    ASSERT_NE(desc, nullptr);
    EXPECT_NE(desc->steinhardt, nullptr);
    EXPECT_EQ(desc->analyzer, nullptr);
  }
}

TEST_F(Structure3DControllerPhaseSearchTests,
       BackgroundPrebakeCachesTrajectoryAndPreservesMotionHalos) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto trajectory = std::make_shared<core::Trajectory>();
  const auto cell = testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 1, 1, 1);
  for (int idx = 0; idx < 3; ++idx) {
    trajectory->addFrame(cell);
  }

  controller.setTrajectory(trajectory);
  controller.setCrystalPreset(CrystalPreset::FCC);
  controller.setPhaseSearchEnabled(true);

  // Wait up to 5 seconds for background pre-bake to cache all 3 frames
  const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(5);
  while (controller.lruCache().size() < 3 && std::chrono::steady_clock::now() < deadline) {
    std::this_thread::sleep_for(std::chrono::milliseconds(10));
  }

  assertCachedFramesLightweight(controller, 3UL);

  // Stepping during active playback must advance smoothly with active halos
  window().global<Structure3DState>().set_structure_3d_is_playing(true);
  controller.handleStepFrame(true);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 1);
  assertAtomsHaveActiveHalos(controller.scene()->atoms());

  controller.handleStepFrame(true);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 2);
  assertAtomsHaveActiveHalos(controller.scene()->atoms());
}

std::shared_ptr<core::Trajectory> buildAffineAndPlasticCuTrajectory(const core::Cell &frame0) {
  const auto &lat0 = frame0.latticeVectors();
  const math::Vector3<real_t> vec_a(lat0[0][0] * static_cast<real_t>(0.95), lat0[0][1], lat0[0][2]);
  const math::Vector3<real_t> vec_b(lat0[1][0], lat0[1][1] * static_cast<real_t>(1.02), lat0[1][2]);
  const math::Vector3<real_t> vec_c(lat0[2][0], lat0[2][1], lat0[2][2] * static_cast<real_t>(1.02));
  core::Cell frame1(vec_a, vec_b, vec_c);
  for (const auto &atom : frame0.atoms()) {
    const auto &pos = atom.position();
    frame1.addAtom(atom.element().symbol,
                   math::Vector3<real_t>{pos.x() * static_cast<real_t>(0.95),
                                         pos.y() * static_cast<real_t>(1.02),
                                         pos.z() * static_cast<real_t>(1.02)});
  }

  core::Cell frame2 = frame0;
  auto &atoms2 = frame2.atoms();
  const auto pos0 = atoms2[0].position();
  atoms2[0].setPosition(
      math::Vector3<real_t>{pos0.x() + static_cast<real_t>(0.5), pos0.y(), pos0.z()});

  auto trajectory = std::make_shared<core::Trajectory>();
  trajectory->addFrame(frame0);
  trajectory->addFrame(frame1);
  trajectory->addFrame(frame2);
  return trajectory;
}

void verifyAffineD2MinZero(Structure3DController &controller, size_t atom_count) {
  controller.setPhaseDescriptor(PhaseDescriptor::D2Min);
  const auto desc_affine = controller.getOrComputeDescriptors(1);
  ASSERT_NE(desc_affine, nullptr);
  ASSERT_EQ(desc_affine->d2_min.size(), atom_count);
  for (const auto val : desc_affine->d2_min) {
    EXPECT_NEAR(static_cast<double>(val), 0.0, 1e-4);
  }
}

void verifyPlasticDisplacement(Structure3DController &controller, size_t atom_count) {
  const auto desc_plastic_d2 = controller.getOrComputeDescriptors(2);
  ASSERT_NE(desc_plastic_d2, nullptr);
  ASSERT_EQ(desc_plastic_d2->d2_min.size(), atom_count);
  EXPECT_GT(static_cast<double>(desc_plastic_d2->d2_min[0]), 0.1);

  controller.setPhaseDescriptor(PhaseDescriptor::Displacement);
  const auto desc_plastic_disp = controller.getOrComputeDescriptors(2);
  ASSERT_NE(desc_plastic_disp, nullptr);
  ASSERT_EQ(desc_plastic_disp->displacement.size(), atom_count);
  EXPECT_NEAR(static_cast<double>(desc_plastic_disp->displacement[0]), 0.5, 1e-3);
}

TEST_F(Structure3DControllerPhaseSearchTests, DisplacementAndD2MinAffineVsPlasticInvariance) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto frame0 = testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 2, 2, 2);
  ASSERT_FALSE(frame0.atoms().empty());
  controller.setTrajectory(buildAffineAndPlasticCuTrajectory(frame0));

  verifyAffineD2MinZero(controller, frame0.atomCount());
  verifyPlasticDisplacement(controller, frame0.atomCount());
}

} // namespace
} // namespace correlation::app
