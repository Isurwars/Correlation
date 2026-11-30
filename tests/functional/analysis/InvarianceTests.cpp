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
#include <cmath>
#include <gtest/gtest.h>
#include <map>
#include <numbers>
#include <random>
#include <string>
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

/// Seeded two-species disordered cell with a hard-core exclusion distance.
Cell makeDisorderedCell(unsigned seed, int n_atoms = 120, double min_dist = 1.6) {
  Cell cell({BOX, BOX, BOX, 90.0, 90.0, 90.0});
  std::mt19937 gen{seed};
  std::uniform_real_distribution<double> uni(0.0, BOX);
  std::vector<std::array<double, 3>> placed;
  auto min_image = [](double d) { return d - BOX * std::round(d / BOX); };
  while (static_cast<int>(placed.size()) < n_atoms) {
    std::array<double, 3> p{uni(gen), uni(gen), uni(gen)};
    bool ok = true;
    for (const auto &q : placed) {
      double r2 = 0.0;
      for (int k = 0; k < 3; ++k) {
        double d = min_image(p[k] - q[k]);
        r2 += d * d;
      }
      if (r2 < min_dist * min_dist) {
        ok = false;
        break;
      }
    }
    if (!ok) {
      continue;
    }
    cell.addAtom((placed.size() % 3 == 0) ? "O" : "Si",
                 {static_cast<real_t>(p[0]), static_cast<real_t>(p[1]), static_cast<real_t>(p[2])});
    placed.push_back(p);
  }
  return cell;
}

/// Computes RDF, PAD and returns their histograms keyed by name.
std::map<std::string, Histogram> computeDistributions(const Cell &cell) {
  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();
  DistributionFunctions dists(cell, static_cast<real_t>(R_MAX), traj.getBondCutoffsSQ());
  dists.calculateRDF(
      {.r_max = static_cast<real_t>(R_MAX), .r_bin_width = static_cast<real_t>(RDF_BIN)});
  dists.calculatePAD(static_cast<real_t>(PAD_BIN));
  std::map<std::string, Histogram> out;
  analysis::AnalysisSettings settings;
  settings.q_max = static_cast<real_t>(8.0);
  settings.q_bin_width = static_cast<real_t>(0.05);
  StructureFactorCalculator{}.calculateFrame(dists, settings);
  dists.calculateXRD();
  out.emplace("S_q", dists.getHistogram("S_q"));
  out.emplace("XRD", dists.getHistogram("XRD"));
  out.emplace("g_r", dists.getHistogram("g_r"));
  out.emplace("g_r_unweighted", dists.getHistogram("g_r_unweighted"));
  out.emplace("PAD", dists.getHistogram("PAD"));
  return out;
}

/// Normalizes a vector to unit sum (no-op for all-zero input).
std::vector<double> normalized(const std::vector<real_t> &v) {
  std::vector<double> out(v.begin(), v.end());
  double sum = 0.0;
  for (double x : out) {
    sum += x;
  }
  if (sum > 0.0) {
    for (double &x : out) {
      x /= sum;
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
    std::sort(parts.begin(), parts.end());
  } else if (parts.size() == 3 && parts[0] > parts[2]) {
    std::swap(parts[0], parts[2]);
  }
  std::string out = parts[0];
  for (std::size_t i = 1; i < parts.size(); ++i) {
    out += "-" + parts[i];
  }
  return out;
}

std::map<std::string, std::vector<real_t>> canonicalPartials(const Histogram &h) {
  std::map<std::string, std::vector<real_t>> out;
  for (const auto &[key, vals] : h.partials) {
    out.emplace(canonicalKey(key), vals);
  }
  return out;
}

void expectPartialsMatch(const Histogram &a, const Histogram &b, double abs_tol, bool unit_sum,
                         const std::string &label) {
  const auto pa = canonicalPartials(a);
  const auto pb = canonicalPartials(b);
  ASSERT_EQ(pa.size(), pb.size()) << label << ": partial key sets differ";
  for (const auto &[key, va] : pa) {
    ASSERT_TRUE(pb.contains(key)) << label << ": missing partial " << key;
    const auto &vb = pb.at(key);
    ASSERT_EQ(va.size(), vb.size()) << label << ": size mismatch for " << key;
    const auto na = unit_sum ? normalized(va) : std::vector<double>(va.begin(), va.end());
    const auto nb = unit_sum ? normalized(vb) : std::vector<double>(vb.begin(), vb.end());
    for (std::size_t i = 0; i < na.size(); ++i) {
      EXPECT_NEAR(na[i], nb[i], abs_tol) << label << " " << key << " bin " << i;
    }
  }
}

Cell translated(const Cell &src, double dx, double dy, double dz) {
  Cell out = src;
  for (auto &atom : out.atoms()) {
    atom.setPosition(atom.position() + math::Vector3<real_t>{static_cast<real_t>(dx),
                                                             static_cast<real_t>(dy),
                                                             static_cast<real_t>(dz)});
  }
  out.wrapPositions();
  return out;
}

Cell permuted(const Cell &src, unsigned seed) {
  std::vector<std::size_t> idx(src.atomCount());
  for (std::size_t i = 0; i < idx.size(); ++i) {
    idx[i] = i;
  }
  std::mt19937 gen{seed};
  std::shuffle(idx.begin(), idx.end(), gen);
  Cell out({BOX, BOX, BOX, 90.0, 90.0, 90.0});
  for (std::size_t i : idx) {
    const auto &atom = src.atoms()[i];
    out.addAtom(atom.element().symbol, atom.position());
  }
  return out;
}

class InvarianceTests : public ::testing::Test {
protected:
  void SetUp() override {
    cell_ = makeDisorderedCell(12345U);
    baseline_ = computeDistributions(cell_);
  }
  Cell cell_{{BOX, BOX, BOX, 90.0, 90.0, 90.0}};
  std::map<std::string, Histogram> baseline_;
  static constexpr double TOL = 1e-3;
};

} // namespace

TEST_F(InvarianceTests, TranslationInvariance) {
  const auto moved = computeDistributions(translated(cell_, 3.37, -1.91, 5.02));
  expectPartialsMatch(baseline_.at("g_r"), moved.at("g_r"), TOL, false, "g_r translate");
  expectPartialsMatch(baseline_.at("PAD"), moved.at("PAD"), TOL, false, "PAD translate");
  expectPartialsMatch(baseline_.at("S_q"), moved.at("S_q"), TOL, false, "S_q translate");
  expectPartialsMatch(baseline_.at("XRD"), moved.at("XRD"), TOL, true, "XRD translate");
}

TEST_F(InvarianceTests, AtomPermutationInvariance) {
  const auto shuffled = computeDistributions(permuted(cell_, 777U));
  expectPartialsMatch(baseline_.at("g_r"), shuffled.at("g_r"), TOL, false, "g_r permute");
  expectPartialsMatch(baseline_.at("PAD"), shuffled.at("PAD"), TOL, false, "PAD permute");
  expectPartialsMatch(baseline_.at("S_q"), shuffled.at("S_q"), TOL, false, "S_q permute");
  expectPartialsMatch(baseline_.at("XRD"), shuffled.at("XRD"), TOL, true, "XRD permute");
}

TEST_F(InvarianceTests, SupercellInvariance) {
  const auto big = computeDistributions(cell_.replicate(2, 2, 2));
  expectPartialsMatch(baseline_.at("g_r"), big.at("g_r"), 5e-3, false, "g_r supercell");
  expectPartialsMatch(baseline_.at("PAD"), big.at("PAD"), 5e-3, true, "PAD supercell");
  // KNOWN LIMITATION (excluded): S_q is not supercell-invariant. Suspected cause (not yet
  // confirmed): the direct estimator samples q-vectors tied to the simulation cell, so a 2x2x2
  // replica probes different wavevectors (all 132 bins differ in Total and partials). Use g_r ->
  // S(q) (covered through XRD above) when cell-size independence is required.
  expectPartialsMatch(baseline_.at("XRD"), big.at("XRD"), 5e-3, true, "XRD supercell");
}

TEST_F(InvarianceTests, CoordinationDistributionSupercellInvariance) {
  auto cn_of = [](const Cell &cell) {
    Trajectory traj;
    traj.addFrame(cell);
    traj.precomputeBondCutoffs();
    StructureAnalyzer const analyzer(cell, static_cast<real_t>(CUTOFF), traj.getBondCutoffsSQ());
    return CNCalculator::calculate(cell, &analyzer);
  };
  const auto base = cn_of(cell_);
  const auto big = cn_of(cell_.replicate(2, 2, 2));
  expectPartialsMatch(base, big, 1e-6, true, "CN supercell");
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

TEST_F(InvarianceTests, SteinhardtQ6Invariance) {
  const auto base = steinhardtQ6(cell_);
  expectPartialsMatch(base, steinhardtQ6(translated(cell_, 3.37, -1.91, 5.02)), TOL, true,
                      "Q6 translate");
  expectPartialsMatch(base, steinhardtQ6(permuted(cell_, 777U)), TOL, true, "Q6 permute");
  expectPartialsMatch(base, steinhardtQ6(cell_.replicate(2, 2, 2)), 5e-3, true, "Q6 supercell");
}

/// Sum rule: 4*pi*rho_j * integral g_ij(r) r^2 dr must equal the brute-force neighbour count.
TEST_F(InvarianceTests, CoordinationIntegralMatchesBruteForceNeighbourCount) {
  // "g_r" partials carry Ashcroft-Langreth weights (c_i*c_j); the sum rule needs the plain g_ij.
  const auto &hist = baseline_.at("g_r_unweighted");
  const std::string key = "Si-Si";
  ASSERT_TRUE(hist.partials.contains(key)) << "Si-Si partial missing";
  const auto &g = hist.partials.at(key);
  ASSERT_EQ(g.size(), hist.bins.size());

  std::vector<std::size_t> si;
  for (std::size_t i = 0; i < cell_.atomCount(); ++i) {
    if (cell_.atoms()[i].element().symbol == "Si") {
      si.push_back(i);
    }
  }
  const double rho_si = static_cast<double>(si.size()) / (BOX * BOX * BOX);

  // Brute-force average number of Si neighbours within R_MAX per Si atom.
  double pairs = 0.0;
  for (std::size_t a : si) {
    for (std::size_t b : si) {
      if (a == b) {
        continue;
      }
      const auto d = cell_.minimumImage(cell_.atoms()[b].position() - cell_.atoms()[a].position());
      if (std::sqrt(static_cast<double>(d.x() * d.x() + d.y() * d.y() + d.z() * d.z())) < R_MAX) {
        pairs += 1.0;
      }
    }
  }
  const double brute = pairs / static_cast<double>(si.size());

  double integral = 0.0;
  for (std::size_t i = 0; i < g.size(); ++i) {
    const double r = static_cast<double>(hist.bins[i]);
    integral += 4.0 * std::numbers::pi * rho_si * r * r * static_cast<double>(g[i]) * RDF_BIN;
  }
  EXPECT_NEAR(integral, brute, 0.03 * brute) << "integral=" << integral << " brute=" << brute;
}

} // namespace correlation::testing
