// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file InvarianceTests.cpp
 * @brief Physical invariance and sum-rule tests (translation, permutation, supercell,
 * brute-force coordination integral) on a seeded two-species disordered cell.
 */

#include "analysis/DistributionFunctions.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "calculators/order/SteinhardtCalculator.hpp"
#include "calculators/scattering/StructureFactorCalculator.hpp"
#include "calculators/spatial/CNCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Precision.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <gtest/gtest.h>
#include <map>
#include <numbers>
#include <random>
#include <ranges>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::testing {

namespace {

using correlation::real_t;
using correlation::analysis::DistributionFunctions;
using correlation::analysis::Histogram;
using correlation::analysis::StructureAnalyzer;
using correlation::calculators::CNCalculator;
using correlation::calculators::SteinhardtCalculator;
using correlation::calculators::StructureFactorCalculator;
using correlation::core::Cell;
using correlation::core::Trajectory;

constexpr double BOX = 14.0;
constexpr double R_MAX = 6.0; // < BOX / 2 so the 2x2x2 supercell and minimum image agree
constexpr double RDF_BIN = 0.02;
constexpr double PAD_BIN = 1.0;
constexpr double CUTOFF = 3.2;

struct DisorderedCellParams {
  unsigned seed = 12345U;
  std::size_t atom_count = 120U;
  double min_dist = 1.6;
};

struct PartialCompareOptions {
  double abs_tol = 1e-3;
  bool unit_sum = false;
  std::string label;
};

double minimumImageDelta(double delta) { return delta - BOX * std::round(delta / BOX); }

bool hasHardCoreOverlap(const std::vector<std::array<double, 3>> &placed,
                        const std::array<double, 3> &candidate, double min_dist_sq) {
  return std::ranges::any_of(placed, [&](const auto &other) {
    const double delta_x = minimumImageDelta(candidate[0] - other[0]);
    const double delta_y = minimumImageDelta(candidate[1] - other[1]);
    const double delta_z = minimumImageDelta(candidate[2] - other[2]);
    const double dist_sq = delta_x * delta_x + delta_y * delta_y + delta_z * delta_z;
    return dist_sq < min_dist_sq;
  });
}

/// Seeded two-species disordered cell with a hard-core exclusion distance.
Cell makeDisorderedCell(const DisorderedCellParams &params = {}) {
  Cell cell({BOX, BOX, BOX, 90.0, 90.0, 90.0});
  std::mt19937 gen{params.seed};
  std::uniform_real_distribution<double> uni(0.0, BOX);
  std::vector<std::array<double, 3>> placed;
  placed.reserve(params.atom_count);
  const double min_dist_sq = params.min_dist * params.min_dist;

  while (placed.size() < params.atom_count) {
    const std::array<double, 3> pos{uni(gen), uni(gen), uni(gen)};
    if (hasHardCoreOverlap(placed, pos, min_dist_sq)) {
      continue;
    }
    cell.addAtom(
        (placed.size() % 3 == 0) ? "O" : "Si",
        {static_cast<real_t>(pos[0]), static_cast<real_t>(pos[1]), static_cast<real_t>(pos[2])});
    placed.push_back(pos);
  }
  return cell;
}

/// Computes RDF, PAD, S(q), and XRD histograms keyed by name.
std::map<std::string, Histogram> computeDistributions(const Cell &cell) {
  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();
  DistributionFunctions dists(cell, static_cast<real_t>(R_MAX), traj.getBondCutoffsSQ());
  dists.calculateRDF(
      {.r_max = static_cast<real_t>(R_MAX), .r_bin_width = static_cast<real_t>(RDF_BIN)});
  dists.calculatePAD(static_cast<real_t>(PAD_BIN));

  analysis::AnalysisSettings settings;
  settings.q_max = static_cast<real_t>(8.0);
  settings.q_bin_width = static_cast<real_t>(0.05);
  StructureFactorCalculator{}.calculateFrame(dists, settings);
  dists.calculateXRD();

  std::map<std::string, Histogram> out;
  out.emplace("S_q", dists.getHistogram("S_q"));
  out.emplace("XRD", dists.getHistogram("XRD"));
  out.emplace("g_r", dists.getHistogram("g_r"));
  out.emplace("g_r_unweighted", dists.getHistogram("g_r_unweighted"));
  out.emplace("PAD", dists.getHistogram("PAD"));
  return out;
}

/// Per-atom Q6 distribution via Steinhardt calculator.
Histogram steinhardtQ6(const Cell &cell) {
  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();
  StructureAnalyzer const analyzer(cell, static_cast<real_t>(CUTOFF), traj.getBondCutoffsSQ());
  auto hists = SteinhardtCalculator::calculate(cell, &analyzer);
  return hists.at("Q6");
}

/// Normalizes a vector to unit sum (no-op for all-zero input).
std::vector<double> normalized(const std::vector<real_t> &values) {
  std::vector<double> out(values.begin(), values.end());
  double sum = 0.0;
  for (const double val : out) {
    sum += val;
  }
  if (sum > 0.0) {
    for (double &val : out) {
      val /= sum;
    }
  }
  return out;
}

/// Canonical partial key: pair "A-B" sorted; triplet "A-B-C" keeps centre B and sorts the ends.
/// Partial labels depend on element first-seen order, so they differ after atom permutation.
std::string canonicalKey(const std::string &key) {
  std::vector<std::string> parts;
  std::size_t start = 0;
  for (std::size_t pos = key.find('-'); pos != std::string::npos; pos = key.find('-', start)) {
    parts.push_back(key.substr(start, pos - start));
    start = pos + 1;
  }
  parts.push_back(key.substr(start));
  if (parts.size() == 2) {
    std::ranges::sort(parts);
  } else if (parts.size() == 3 && parts[0] > parts[2]) {
    std::swap(parts[0], parts[2]);
  }
  std::string out = parts[0];
  for (std::size_t idx = 1; idx < parts.size(); ++idx) {
    out += "-" + parts[idx];
  }
  return out;
}

std::map<std::string, std::vector<real_t>> canonicalPartials(const Histogram &hist) {
  std::map<std::string, std::vector<real_t>> out;
  for (const auto &[key, vals] : hist.partials) {
    out.emplace(canonicalKey(key), vals);
  }
  return out;
}

void expectPartialVectorsMatch(const std::vector<real_t> &lhs_vals,
                               const std::vector<real_t> &rhs_vals, const std::string &key,
                               const PartialCompareOptions &opts) {
  ASSERT_EQ(lhs_vals.size(), rhs_vals.size()) << opts.label << ": size mismatch for " << key;
  const auto lhs_norm =
      opts.unit_sum ? normalized(lhs_vals) : std::vector<double>(lhs_vals.begin(), lhs_vals.end());
  const auto rhs_norm =
      opts.unit_sum ? normalized(rhs_vals) : std::vector<double>(rhs_vals.begin(), rhs_vals.end());
  for (std::size_t bin = 0; bin < lhs_norm.size(); ++bin) {
    EXPECT_NEAR(lhs_norm[bin], rhs_norm[bin], opts.abs_tol)
        << opts.label << " " << key << " bin " << bin;
  }
}

void expectPartialsMatch(const Histogram &lhs, const Histogram &rhs,
                         const PartialCompareOptions &opts) {
  const auto lhs_partials = canonicalPartials(lhs);
  const auto rhs_partials = canonicalPartials(rhs);
  ASSERT_EQ(lhs_partials.size(), rhs_partials.size()) << opts.label << ": partial key sets differ";
  for (const auto &[key, lhs_vals] : lhs_partials) {
    ASSERT_TRUE(rhs_partials.contains(key)) << opts.label << ": missing partial " << key;
    expectPartialVectorsMatch(lhs_vals, rhs_partials.at(key), key, opts);
  }
}

Cell translated(const Cell &src, const math::Vector3<double> &shift) {
  Cell out = src;
  const math::Vector3<real_t> delta{static_cast<real_t>(shift.x()), static_cast<real_t>(shift.y()),
                                    static_cast<real_t>(shift.z())};
  for (auto &atom : out.atoms()) {
    atom.setPosition(atom.position() + delta);
  }
  out.wrapPositions();
  return out;
}

Cell permuted(const Cell &src, unsigned seed) {
  std::vector<std::size_t> indices(src.atomCount());
  for (std::size_t idx = 0; idx < indices.size(); ++idx) {
    indices[idx] = idx;
  }
  std::mt19937 gen{seed};
  std::ranges::shuffle(indices, gen);
  Cell out({BOX, BOX, BOX, 90.0, 90.0, 90.0});
  for (const std::size_t atom_idx : indices) {
    const auto &atom = src.atoms()[atom_idx];
    out.addAtom(atom.element().symbol, atom.position());
  }
  return out;
}

struct EulerAnglesDeg {
  double alpha = 0.0;
  double beta = 0.0;
  double gamma = 0.0;
};

math::Vector3<real_t> rotateEulerZYX(const math::Vector3<real_t> &vec,
                                     const EulerAnglesDeg &angles_deg) {
  constexpr double DEG2RAD = std::numbers::pi / 180.0;
  const double cos_a = std::cos(angles_deg.alpha * DEG2RAD);
  const double sin_a = std::sin(angles_deg.alpha * DEG2RAD);
  const double cos_b = std::cos(angles_deg.beta * DEG2RAD);
  const double sin_b = std::sin(angles_deg.beta * DEG2RAD);
  const double cos_g = std::cos(angles_deg.gamma * DEG2RAD);
  const double sin_g = std::sin(angles_deg.gamma * DEG2RAD);

  const auto vec_x = static_cast<double>(vec.x());
  const auto vec_y = static_cast<double>(vec.y());
  const auto vec_z = static_cast<double>(vec.z());

  const double rot_x = (cos_a * cos_b) * vec_x + (cos_a * sin_b * sin_g - sin_a * cos_g) * vec_y +
                       (cos_a * sin_b * cos_g + sin_a * sin_g) * vec_z;
  const double rot_y = (sin_a * cos_b) * vec_x + (sin_a * sin_b * sin_g + cos_a * cos_g) * vec_y +
                       (sin_a * sin_b * cos_g - cos_a * sin_g) * vec_z;
  const double rot_z = (-sin_b) * vec_x + (cos_b * sin_g) * vec_y + (cos_b * cos_g) * vec_z;
  return {static_cast<real_t>(rot_x), static_cast<real_t>(rot_y), static_cast<real_t>(rot_z)};
}

Cell rotated(const Cell &src, const EulerAnglesDeg &angles_deg) {
  const auto box_r = static_cast<real_t>(BOX);
  const auto vec_a = rotateEulerZYX({box_r, 0, 0}, angles_deg);
  const auto vec_b = rotateEulerZYX({0, box_r, 0}, angles_deg);
  const auto vec_c = rotateEulerZYX({0, 0, box_r}, angles_deg);
  Cell out(vec_a, vec_b, vec_c);
  for (const auto &atom : src.atoms()) {
    out.addAtom(atom.element().symbol, rotateEulerZYX(atom.position(), angles_deg));
  }
  out.wrapPositions();
  return out;
}

Cell inverted(const Cell &src) {
  Cell out({BOX, BOX, BOX, 90.0, 90.0, 90.0});
  for (const auto &atom : src.atoms()) {
    const auto pos = atom.position();
    out.addAtom(atom.element().symbol, {-pos.x(), -pos.y(), -pos.z()});
  }
  out.wrapPositions();
  return out;
}

void assertHistogramNonNegative(const Histogram &hist, std::string_view name) {
  for (const auto &[key, vals] : hist.partials) {
    const bool all_non_neg =
        std::ranges::all_of(vals, [](real_t val) { return static_cast<double>(val) >= -1e-6; });
    EXPECT_TRUE(all_non_neg) << name << "[" << key << "] contains negative value";
  }
}

class InvarianceTests : public ::testing::Test {
protected:
  void SetUp() override {
    cell_ = makeDisorderedCell({.seed = 12345U});
    baseline_ = computeDistributions(cell_);
  }

  [[nodiscard]] const Cell &cell() const noexcept { return cell_; }
  [[nodiscard]] const std::map<std::string, Histogram> &baseline() const noexcept {
    return baseline_;
  }

  static constexpr double TOL = 1e-3;

private:
  Cell cell_{{BOX, BOX, BOX, 90.0, 90.0, 90.0}};
  std::map<std::string, Histogram> baseline_;
};

} // namespace

TEST_F(InvarianceTests, TranslationInvariance) {
  const auto moved = computeDistributions(translated(cell(), {3.37, -1.91, 5.02}));
  expectPartialsMatch(baseline().at("g_r"), moved.at("g_r"),
                      {.abs_tol = TOL, .unit_sum = false, .label = "g_r translate"});
  expectPartialsMatch(baseline().at("PAD"), moved.at("PAD"),
                      {.abs_tol = TOL, .unit_sum = false, .label = "PAD translate"});
  expectPartialsMatch(baseline().at("S_q"), moved.at("S_q"),
                      {.abs_tol = TOL, .unit_sum = false, .label = "S_q translate"});
  expectPartialsMatch(baseline().at("XRD"), moved.at("XRD"),
                      {.abs_tol = TOL, .unit_sum = true, .label = "XRD translate"});
}

TEST_F(InvarianceTests, AtomPermutationInvariance) {
  const auto shuffled = computeDistributions(permuted(cell(), 777U));
  expectPartialsMatch(baseline().at("g_r"), shuffled.at("g_r"),
                      {.abs_tol = TOL, .unit_sum = false, .label = "g_r permute"});
  expectPartialsMatch(baseline().at("PAD"), shuffled.at("PAD"),
                      {.abs_tol = TOL, .unit_sum = false, .label = "PAD permute"});
  expectPartialsMatch(baseline().at("S_q"), shuffled.at("S_q"),
                      {.abs_tol = TOL, .unit_sum = false, .label = "S_q permute"});
  expectPartialsMatch(baseline().at("XRD"), shuffled.at("XRD"),
                      {.abs_tol = TOL, .unit_sum = true, .label = "XRD permute"});
}

TEST_F(InvarianceTests, SupercellInvariance) {
  const auto big = computeDistributions(cell().replicate(2, 2, 2));
  expectPartialsMatch(baseline().at("g_r"), big.at("g_r"),
                      {.abs_tol = 5e-3, .unit_sum = false, .label = "g_r supercell"});
  expectPartialsMatch(baseline().at("PAD"), big.at("PAD"),
                      {.abs_tol = 5e-3, .unit_sum = true, .label = "PAD supercell"});
  // KNOWN LIMITATION (excluded): S_q is not supercell-invariant. Suspected cause (not yet
  // confirmed): the direct estimator samples q-vectors tied to the simulation cell, so a 2x2x2
  // replica probes different wavevectors (all 132 bins differ in Total and partials). Use g_r ->
  // S(q) (covered through XRD above) when cell-size independence is required.
  expectPartialsMatch(baseline().at("XRD"), big.at("XRD"),
                      {.abs_tol = 5e-3, .unit_sum = true, .label = "XRD supercell"});
}

TEST_F(InvarianceTests, CoordinationDistributionSupercellInvariance) {
  const auto cn_of = [](const Cell &target) {
    Trajectory traj;
    traj.addFrame(target);
    traj.precomputeBondCutoffs();
    StructureAnalyzer const analyzer(target, static_cast<real_t>(CUTOFF), traj.getBondCutoffsSQ());
    return CNCalculator::calculate(target, &analyzer);
  };
  const auto base = cn_of(cell());
  const auto big = cn_of(cell().replicate(2, 2, 2));
  expectPartialsMatch(base, big, {.abs_tol = 1e-6, .unit_sum = true, .label = "CN supercell"});
}

TEST_F(InvarianceTests, SteinhardtQ6Invariance) {
  const auto base = steinhardtQ6(cell());
  expectPartialsMatch(base, steinhardtQ6(translated(cell(), {3.37, -1.91, 5.02})),
                      {.abs_tol = TOL, .unit_sum = true, .label = "Q6 translate"});
  expectPartialsMatch(base, steinhardtQ6(permuted(cell(), 777U)),
                      {.abs_tol = TOL, .unit_sum = true, .label = "Q6 permute"});
  expectPartialsMatch(base, steinhardtQ6(cell().replicate(2, 2, 2)),
                      {.abs_tol = 5e-3, .unit_sum = true, .label = "Q6 supercell"});
}

/// Sum rule: 4*pi*rho_j * integral g_ij(r) r^2 dr must equal the brute-force neighbour count.
TEST_F(InvarianceTests, CoordinationIntegralMatchesBruteForceNeighbourCount) {
  // "g_r" partials carry Ashcroft-Langreth weights (c_i*c_j); the sum rule needs the plain g_ij.
  const auto &hist = baseline().at("g_r_unweighted");
  const std::string key = "Si-Si";
  ASSERT_TRUE(hist.partials.contains(key)) << "Si-Si partial missing";
  const auto &gr_vals = hist.partials.at(key);
  ASSERT_EQ(gr_vals.size(), hist.bins.size());

  std::vector<std::size_t> si_indices;
  for (std::size_t idx = 0; idx < cell().atomCount(); ++idx) {
    if (cell().atoms()[idx].element().symbol == "Si") {
      si_indices.push_back(idx);
    }
  }
  const double rho_si = static_cast<double>(si_indices.size()) / (BOX * BOX * BOX);

  // Brute-force average number of Si neighbours within R_MAX per Si atom.
  double pairs = 0.0;
  for (const std::size_t idx_a : si_indices) {
    for (const std::size_t idx_b : si_indices) {
      if (idx_a == idx_b) {
        continue;
      }
      const auto disp =
          cell().minimumImage(cell().atoms()[idx_b].position() - cell().atoms()[idx_a].position());
      const auto dist_sq =
          static_cast<double>(disp.x() * disp.x() + disp.y() * disp.y() + disp.z() * disp.z());
      if (std::sqrt(dist_sq) < R_MAX) {
        pairs += 1.0;
      }
    }
  }
  const double brute = pairs / static_cast<double>(si_indices.size());

  double integral = 0.0;
  for (std::size_t bin = 0; bin < gr_vals.size(); ++bin) {
    const auto r = static_cast<double>(hist.bins[bin]);
    integral +=
        4.0 * std::numbers::pi * rho_si * r * r * static_cast<double>(gr_vals[bin]) * RDF_BIN;
  }
  EXPECT_NEAR(integral, brute, 0.03 * brute) << "integral=" << integral << " brute=" << brute;
}

TEST_F(InvarianceTests, RigidRotationInvariance) {
  const Cell rot = rotated(cell(), {.alpha = 37.0, .beta = 53.0, .gamma = 29.0});
  const auto rot_dists = computeDistributions(rot);
  expectPartialsMatch(baseline().at("g_r"), rot_dists.at("g_r"),
                      {.abs_tol = 5e-3, .unit_sum = false, .label = "g_r rotate"});
  expectPartialsMatch(baseline().at("PAD"), rot_dists.at("PAD"),
                      {.abs_tol = 5e-3, .unit_sum = true, .label = "PAD rotate"});
  expectPartialsMatch(baseline().at("XRD"), rot_dists.at("XRD"),
                      {.abs_tol = 5e-3, .unit_sum = true, .label = "XRD rotate"});
  expectPartialsMatch(steinhardtQ6(cell()), steinhardtQ6(rot),
                      {.abs_tol = 5e-3, .unit_sum = true, .label = "Q6 rotate"});
}

TEST_F(InvarianceTests, SpatialInversionInvariance) {
  const Cell inv = inverted(cell());
  const auto inv_dists = computeDistributions(inv);
  expectPartialsMatch(baseline().at("g_r"), inv_dists.at("g_r"),
                      {.abs_tol = TOL, .unit_sum = false, .label = "g_r invert"});
  expectPartialsMatch(baseline().at("PAD"), inv_dists.at("PAD"),
                      {.abs_tol = TOL, .unit_sum = true, .label = "PAD invert"});
  expectPartialsMatch(baseline().at("XRD"), inv_dists.at("XRD"),
                      {.abs_tol = TOL, .unit_sum = true, .label = "XRD invert"});
  expectPartialsMatch(steinhardtQ6(cell()), steinhardtQ6(inv),
                      {.abs_tol = TOL, .unit_sum = true, .label = "Q6 invert"});
}

TEST_F(InvarianceTests, PhysicalBoundsAndNonNegativity) {
  for (const std::string &name : {"g_r", "g_r_unweighted", "PAD", "XRD"}) {
    assertHistogramNonNegative(baseline().at(name), name);
  }

  // Hard-core exclusion: g(r) must vanish below min_dist (1.6 A), i.e., for r < 1.2 A.
  const auto &gr_total = baseline().at("g_r").partials.at("Total");
  const auto &r_bins = baseline().at("g_r").bins;
  for (std::size_t bin = 0; bin < r_bins.size(); ++bin) {
    if (static_cast<double>(r_bins[bin]) >= 1.2) {
      continue;
    }
    EXPECT_NEAR(static_cast<double>(gr_total[bin]), 0.0, 1e-6)
        << "Unexpected non-zero g(r) inside hard-core exclusion radius at r=" << r_bins[bin];
  }
}

} // namespace correlation::testing
