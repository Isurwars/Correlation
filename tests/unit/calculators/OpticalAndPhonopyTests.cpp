/**
 * @file OpticalAndPhonopyTests.cpp
 * @brief Physics and unit validation tests for OpticalPropertiesCalculator, PhonopyExporter,
 *        MDEnsemble::NPTMTK, CastepBinaryParsers (.pdos_bin/.elnes_bin), and 3D lasso/trajectory
 *        overlays.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/OpticalPropertiesCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Precision.hpp"
#include "mlip/MLIPInterface.hpp"
#include "render3d/Camera3D.hpp"
#include "render3d/RayPicker.hpp"
#include "render3d/Scene3D.hpp"
#include "results/parsers/CastepBinaryParsers.hpp"
#include "simulation/MDDriver.hpp"
#include "writers/PhonopyExporter.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

using correlation::real_t;
using correlation::calculators::electronic::OpticalPropertiesCalculator;
using correlation::core::Cell;
using correlation::core::Trajectory;
using correlation::math::Matrix3;
using correlation::math::Vector3;
using correlation::mlip::MLIPInterface;
using correlation::mlip::MLIPOutput;
using correlation::render3d::Camera3D;
using correlation::render3d::Scene3D;
using correlation::results::CalculationResult;
using correlation::results::PhononData;
using correlation::results::PhononMode;
using correlation::results::parsers::CastepElnesBinParser;
using correlation::results::parsers::CastepPdosBinParser;
using correlation::simulation::MDDriver;
using correlation::simulation::MDEnsemble;
using correlation::simulation::MDOptions;
using correlation::writers::PhonopyExporter;

void writeFortranRecord(std::ofstream &out, const void *data, std::uint32_t bytes) {
  out.write(reinterpret_cast<const char *>(&bytes), sizeof(bytes));
  out.write(static_cast<const char *>(data), static_cast<std::streamsize>(bytes));
  out.write(reinterpret_cast<const char *>(&bytes), sizeof(bytes));
}

void writeFortranInt(std::ofstream &out, std::int32_t val) {
  writeFortranRecord(out, &val, sizeof(val));
}

class SimpleMtkModel final : public MLIPInterface {
public:
  [[nodiscard]] std::string getModelName() const override { return "SimpleMtkModel"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    out.forces.assign(cell.atomCount(), Vector3<real_t>{0.0F, 0.0F, 0.0F});
    const auto lat_a = static_cast<double>(cell.latticeParameters().at(0));
    const double delta = lat_a - 10.0;
    out.total_energy = static_cast<real_t>(5.0 * delta * delta);
    out.stress = Matrix3<real_t>::identity() * static_cast<real_t>(0.01 * delta);
    return out;
  }
};

void verifyOpticalIdentities(
    const correlation::calculators::electronic::OpticalPropertiesResult &res) {
  for (std::size_t idx = 0U; idx < res.energies_ev.size(); ++idx) {
    const double ref_n = res.refractive_index[idx];
    const double ext_k = res.extinction_k[idx];
    EXPECT_NEAR(ref_n * ref_n - ext_k * ext_k, res.epsilon1[idx], 1e-9);
    EXPECT_NEAR(2.0 * ref_n * ext_k, res.epsilon2[idx], 1e-9);
    EXPECT_GE(res.reflectivity[idx], 0.0);
    EXPECT_LE(res.reflectivity[idx], 1.0);
  }
}

TEST(OpticalAndPhonopyTests, KramersKronigAndOpticalIdentities) {
  constexpr std::size_t NPTS = 401U;
  std::vector<double> energies(NPTS, 0.0);
  std::vector<double> eps2(NPTS, 0.0);
  for (std::size_t idx = 0U; idx < NPTS; ++idx) {
    const double omega = static_cast<double>(idx) * 0.05;
    energies[idx] = omega;
    // Smooth Gaussian absorption band centered at 4.0 eV.
    const double diff = (omega - 4.0) / 0.5;
    eps2[idx] = 6.0 * std::exp(-0.5 * diff * diff);
  }

  const auto res = OpticalPropertiesCalculator::fromImaginaryDielectric(energies, eps2, 0.05);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_GT(res.value().static_dielectric_eps0, 1.5);
  EXPECT_GT(res.value().f_sum_integral_ev2, 10.0);
  verifyOpticalIdentities(res.value());
}

TEST(OpticalAndPhonopyTests, PhonopyForceConstantsAndBandYamlExport) {
  const auto tmp_dir = std::filesystem::temp_directory_path() / "corr_phonopy_test";
  std::filesystem::create_directories(tmp_dir);

  const std::vector<double> fc_mat(36U, 0.25);
  const auto fc_path = tmp_dir / "FORCE_CONSTANTS";
  ASSERT_TRUE(PhonopyExporter::writeForceConstants(fc_path, fc_mat, 2U).has_value());
  ASSERT_TRUE(std::filesystem::exists(fc_path));

  PhononData phonons;
  phonons.qpoints.push_back({0.0, 0.0, 0.0});
  PhononMode mode;
  mode.frequency_cm1 = 333.56410; // ~10.0 THz
  mode.eigenvectors = {{0.7071, 0.0, 0.0}, {-0.7071, 0.0, 0.0}};
  phonons.modes_by_qpoint.push_back({mode});

  Cell cell({5.0F, 5.0F, 5.0F, 90.0F, 90.0F, 90.0F});
  cell.addAtom("Si", {0.0F, 0.0F, 0.0F});
  cell.addAtom("Si", {2.5F, 2.5F, 2.5F});

  const auto yaml_path = tmp_dir / "band.yaml";
  ASSERT_TRUE(PhonopyExporter::writeBandYaml(yaml_path, phonons, &cell).has_value());
  std::ifstream ifs(yaml_path);
  const std::string content((std::istreambuf_iterator<char>(ifs)),
                            std::istreambuf_iterator<char>());
  EXPECT_NE(content.find("nqpoint: 1"), std::string::npos);
  EXPECT_NE(content.find("frequency: 10.000"), std::string::npos);
  std::filesystem::remove_all(tmp_dir);
}

TEST(OpticalAndPhonopyTests, MtkNptBarostatRunsCleanly) {
  Cell cell({10.2F, 10.2F, 10.2F, 90.0F, 90.0F, 90.0F});
  cell.addAtom("Si", {2.0F, 2.0F, 2.0F});
  cell.addAtom("Si", {6.0F, 6.0F, 6.0F});

  MDOptions opts;
  opts.ensemble = MDEnsemble::NPTMTK;
  opts.num_steps = 80;
  opts.timestep_fs = 1.0;
  opts.temperature_k = 300.0;
  opts.pressure_gpa = 0.0;
  const SimpleMtkModel model;

  const auto res = MDDriver::run(cell, model, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res.value().thermo.rowCount(), 81U);
  EXPECT_GT(res.value().mean_temperature_k, 10.0);
}

TEST(OpticalAndPhonopyTests, CastepBinaryPdosAndElnesParsers) {
  const auto tmp_dir = std::filesystem::temp_directory_path() / "corr_castep_bin_test";
  std::filesystem::create_directories(tmp_dir);
  const auto pdos_path = tmp_dir / "sample.pdos_bin";
  {
    std::ofstream out(pdos_path, std::ios::binary);
    const double version = 1.0;
    const std::string header = "CASTEP PDOS";
    writeFortranRecord(out, &version, sizeof(version));
    writeFortranRecord(out, header.data(), static_cast<std::uint32_t>(header.size()));
    writeFortranInt(out, 1); // nkpts
    writeFortranInt(out, 1); // nspins
    writeFortranInt(out, 2); // norbs
    writeFortranInt(out, 1); // max_bands
    const std::array<std::int32_t, 2> species{1, 1};
    const std::array<std::int32_t, 2> ions{1, 1};
    const std::array<std::int32_t, 2> ams{0, 1};
    writeFortranRecord(out, species.data(), 8U);
    writeFortranRecord(out, ions.data(), 8U);
    writeFortranRecord(out, ams.data(), 8U);
    const std::array<double, 4> kpt_rec{1.0, 0.0, 0.0, 0.0};
    writeFortranRecord(out, kpt_rec.data(), 32U);
    writeFortranInt(out, 1);
    writeFortranInt(out, 1);
    const std::array<double, 2> weights{0.35, 0.65};
    writeFortranRecord(out, weights.data(), 16U);
  }

  const CastepPdosBinParser pdos_parser;
  EXPECT_TRUE(pdos_parser.canParse(pdos_path));
  CalculationResult res{};
  ASSERT_TRUE(pdos_parser.parseInto(pdos_path, res).has_value());
  ASSERT_TRUE(res.pdos.has_value());
  EXPECT_EQ(res.pdos.value().num_orbitals, 2);
  EXPECT_NEAR(res.pdos.value().weights[0], 0.35, 1e-12);
  EXPECT_NEAR(res.pdos.value().weights[1], 0.65, 1e-12);

  const auto elnes_path = tmp_dir / "sample.elnes_bin";
  {
    std::ofstream out(elnes_path, std::ios::binary);
    const std::array<double, 3> payload{1.0, 2.0, 3.0};
    writeFortranRecord(out, payload.data(), 24U);
  }
  const CastepElnesBinParser elnes_parser;
  ASSERT_TRUE(elnes_parser.parseInto(elnes_path, res).has_value());
  EXPECT_EQ(res.metadata["elnes_bin_records"], "1");
  std::filesystem::remove_all(tmp_dir);
}

TEST(OpticalAndPhonopyTests, RayPickerLassoAndScene3DTrajectoryLines) {
  Cell cell({10.0F, 10.0F, 10.0F, 90.0F, 90.0F, 90.0F});
  cell.addAtom("Si", {5.0F, 5.0F, 5.0F});
  cell.addAtom("O", {9.5F, 9.5F, 5.0F});

  const auto scene = Scene3D::fromCell(cell);
  ASSERT_NE(scene, nullptr);
  Camera3D camera;
  camera.setViewport(800.0F, 600.0F);
  camera.setTarget({5.0F, 5.0F, 5.0F});
  camera.setOrientation(0.0F, 0.0F);
  camera.setDistance(30.0F);

  const auto all_hits =
      correlation::render3d::pickAtomsInBox(camera, *scene, {0.0F, 0.0F}, {1.0F, 1.0F});
  EXPECT_EQ(all_hits.size(), 2U);

  Trajectory traj;
  traj.addFrame(cell);
  Cell cell2 = cell;
  cell2.atoms()[0].setPosition({5.5F, 5.0F, 5.0F});
  traj.addFrame(cell2);
  const std::array<std::size_t, 1> target{0U};
  scene->addAtomLabels(cell, target);
  scene->addTrajectoryLines(traj, target);
  EXPECT_EQ(scene->annotations().size(), 1U);
  EXPECT_FALSE(scene->guideLines().empty());
}

} // namespace
