/**
 * @file KPathGenerator.cpp
 * @brief Implementation of Setyawan & Curtarolo (2010) high-symmetry Brillouin-zone k-paths.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/kspace/KPathGenerator.hpp"
#include "math/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace correlation::core::kspace {

namespace {

using PointMap = std::map<std::string, std::array<double, 3>>;
using PathChains = std::vector<std::vector<std::string>>;

struct BravaisSpec {
  std::string extended_label;
  PointMap points;
  PathChains chains;
};

[[nodiscard]] double degToRad(double deg) noexcept { return deg * math::DEG_TO_RAD; }

[[nodiscard]] BravaisSpec makeCubicP() {
  return {
      "CUB",
      {{"G", {0.0, 0.0, 0.0}},
       {"M", {0.5, 0.5, 0.0}},
       {"R", {0.5, 0.5, 0.5}},
       {"X", {0.0, 0.5, 0.0}}},
      {{"G", "X", "M", "G", "R", "X"}, {"M", "R"}},
  };
}

[[nodiscard]] BravaisSpec makeCubicF() {
  return {
      "FCC",
      {{"G", {0.0, 0.0, 0.0}},
       {"K", {0.375, 0.375, 0.75}},
       {"L", {0.5, 0.5, 0.5}},
       {"U", {0.625, 0.25, 0.625}},
       {"W", {0.5, 0.25, 0.75}},
       {"X", {0.5, 0.0, 0.5}}},
      {{"G", "X", "W", "K", "G", "L", "U", "W", "L", "K"}, {"U", "X"}},
  };
}

[[nodiscard]] BravaisSpec makeCubicI() {
  return {
      "BCC",
      {{"G", {0.0, 0.0, 0.0}},
       {"H", {0.5, -0.5, 0.5}},
       {"P", {0.25, 0.25, 0.25}},
       {"N", {0.0, 0.0, 0.5}}},
      {{"G", "H", "N", "G", "P", "H"}, {"P", "N"}},
  };
}

[[nodiscard]] BravaisSpec makeTetragonalP() {
  return {
      "TET",
      {{"G", {0.0, 0.0, 0.0}},
       {"A", {0.5, 0.5, 0.5}},
       {"M", {0.5, 0.5, 0.0}},
       {"R", {0.0, 0.5, 0.5}},
       {"X", {0.0, 0.5, 0.0}},
       {"Z", {0.0, 0.0, 0.5}}},
      {{"G", "X", "M", "G", "Z", "R", "A", "Z"}, {"X", "R"}, {"M", "A"}},
  };
}

[[nodiscard]] BravaisSpec makeTetragonalI(double a, double c) {
  if (c < a) {
    const double eta = (1.0 + (c * c) / (a * a)) * 0.25;
    return {
        "BCT1",
        {{"G", {0.0, 0.0, 0.0}},
         {"M", {-0.5, 0.5, 0.5}},
         {"N", {0.0, 0.5, 0.0}},
         {"P", {0.25, 0.25, 0.25}},
         {"X", {0.0, 0.0, 0.5}},
         {"Z", {eta, eta, -eta}},
         {"Z1", {-eta, 1.0 - eta, eta}}},
        {{"G", "X", "M", "G", "Z", "P", "N", "Z1", "M"}, {"X", "P"}},
    };
  }
  const double eta = (1.0 + (a * a) / (c * c)) * 0.25;
  const double zeta = (a * a) / (2.0 * c * c);
  return {
      "BCT2",
      {{"G", {0.0, 0.0, 0.0}},
       {"N", {0.0, 0.5, 0.0}},
       {"P", {0.25, 0.25, 0.25}},
       {"S", {-eta, eta, eta}},
       {"S1", {eta, 1.0 - eta, -eta}},
       {"X", {0.0, 0.0, 0.5}},
       {"Y", {-zeta, zeta, 0.5}},
       {"Y1", {0.5, 0.5, -zeta}},
       {"Z", {0.5, 0.5, -0.5}}},
      {{"G", "X", "Y", "S", "G", "Z", "S1", "N", "P", "Y1", "Z"}, {"X", "P"}},
  };
}

[[nodiscard]] BravaisSpec makeOrthorhombicP() {
  return {
      "ORC",
      {{"G", {0.0, 0.0, 0.0}},
       {"R", {0.5, 0.5, 0.5}},
       {"S", {0.5, 0.5, 0.0}},
       {"T", {0.0, 0.5, 0.5}},
       {"U", {0.5, 0.0, 0.5}},
       {"X", {0.5, 0.0, 0.0}},
       {"Y", {0.0, 0.5, 0.0}},
       {"Z", {0.0, 0.0, 0.5}}},
      {{"G", "X", "S", "Y", "G", "Z", "U", "R", "T", "Z"}, {"Y", "T"}, {"U", "X"}, {"S", "R"}},
  };
}

[[nodiscard]] BravaisSpec makeOrthorhombicC(double a, double b) {
  const double zeta = (1.0 + (a * a) / (b * b)) * 0.25;
  return {
      "ORCC",
      {{"G", {0.0, 0.0, 0.0}},
       {"A", {zeta, zeta, 0.5}},
       {"A1", {-zeta, 1.0 - zeta, 0.5}},
       {"R", {0.0, 0.5, 0.5}},
       {"S", {0.0, 0.5, 0.0}},
       {"T", {-0.5, 0.5, 0.5}},
       {"X", {zeta, zeta, 0.0}},
       {"X1", {-zeta, 1.0 - zeta, 0.0}},
       {"Y", {-0.5, 0.5, 0.0}},
       {"Z", {0.0, 0.0, 0.5}}},
      {{"G", "X", "S", "R", "A", "Z", "G", "Y", "X1", "A1", "T", "Y"}, {"Z", "T"}},
  };
}

[[nodiscard]] BravaisSpec makeOrthorhombicI(double a, double b, double c) {
  const double zeta = (1.0 + (a * a) / (c * c)) * 0.25;
  const double eta = (1.0 + (b * b) / (c * c)) * 0.25;
  const double delta = (b * b - a * a) / (4.0 * c * c);
  const double mu = (a * a + b * b) / (4.0 * c * c);
  return {
      "ORCI",
      {{"G", {0.0, 0.0, 0.0}},
       {"L", {-mu, mu, 0.5 - delta}},
       {"L1", {mu, -mu, 0.5 + delta}},
       {"L2", {0.5 - delta, 0.5 + delta, -mu}},
       {"R", {0.0, 0.5, 0.0}},
       {"S", {0.5, 0.0, 0.0}},
       {"T", {0.0, 0.0, 0.5}},
       {"W", {0.25, 0.25, 0.25}},
       {"X", {-zeta, zeta, zeta}},
       {"X1", {zeta, 1.0 - zeta, -zeta}},
       {"Y", {eta, -eta, eta}},
       {"Y1", {1.0 - eta, eta, -eta}},
       {"Z", {0.5, 0.5, -0.5}}},
      {{"G", "X", "L", "T", "W", "R", "X1", "Z", "G", "Y", "S", "W"}, {"L1", "Y"}, {"Y1", "Z"}},
  };
}

[[nodiscard]] BravaisSpec makeOrthorhombicF(double a, double b, double c) {
  const double inv_a2 = 1.0 / (a * a);
  const double inv_b2 = 1.0 / (b * b);
  const double inv_c2 = 1.0 / (c * c);
  const double zeta = (1.0 + (a * a) / (b * b) - (a * a) / (c * c)) * 0.25;
  const double eta = (1.0 + (a * a) / (b * b) + (a * a) / (c * c)) * 0.25;

  if (inv_a2 >= inv_b2 + inv_c2) {
    return {
        "ORCF1",
        {{"G", {0.0, 0.0, 0.0}},
         {"A", {0.5, 0.5 + zeta, zeta}},
         {"A1", {0.5, 0.5 - zeta, 1.0 - zeta}},
         {"L", {0.5, 0.5, 0.5}},
         {"T", {1.0, 0.5, 0.5}},
         {"X", {0.0, eta, eta}},
         {"X1", {1.0, 1.0 - eta, 1.0 - eta}},
         {"Y", {0.5, 0.0, 0.5}},
         {"Z", {0.5, 0.5, 0.0}}},
        {{"G", "Y", "T", "Z", "G", "X", "A1", "Y"}, {"T", "X1"}, {"X", "A", "Z"}, {"L", "G"}},
    };
  }
  const double delta = (1.0 + (b * b) / (a * a) - (b * b) / (c * c)) * 0.25;
  const double phi = (1.0 + (c * c) / (b * b) - (c * c) / (a * a)) * 0.25;
  return {
      "ORCF2",
      {{"G", {0.0, 0.0, 0.0}},
       {"C", {0.5, 0.5 - eta, 1.0 - eta}},
       {"C1", {0.5, 0.5 + eta, eta}},
       {"D", {0.5 - delta, 0.5, 1.0 - delta}},
       {"D1", {0.5 + delta, 0.5, delta}},
       {"L", {0.5, 0.5, 0.5}},
       {"H", {1.0 - phi, 0.5 - phi, 0.5}},
       {"H1", {phi, 0.5 + phi, 0.5}},
       {"X", {0.0, 0.5, 0.5}},
       {"Y", {0.5, 0.0, 0.5}},
       {"Z", {0.5, 0.5, 0.0}}},
      {{"G", "Y", "C", "D", "X", "G", "Z", "D1", "H", "C"}, {"C1", "Z"}, {"X", "H1"}, {"H", "Y"}, {"L", "G"}},
  };
}

[[nodiscard]] BravaisSpec makeHexagonalP() {
  return {
      "HEX",
      {{"G", {0.0, 0.0, 0.0}},
       {"A", {0.0, 0.0, 0.5}},
       {"H", {1.0 / 3.0, 1.0 / 3.0, 0.5}},
       {"K", {1.0 / 3.0, 1.0 / 3.0, 0.0}},
       {"L", {0.5, 0.0, 0.5}},
       {"M", {0.5, 0.0, 0.0}}},
      {{"G", "M", "K", "G", "A", "L", "H", "A"}, {"L", "M"}, {"K", "H"}},
  };
}

[[nodiscard]] BravaisSpec makeRhombohedralR(double alpha_deg) {
  const double alpha = degToRad(alpha_deg);
  if (alpha_deg < 90.0) {
    const double eta = (1.0 + 4.0 * std::cos(alpha)) / (2.0 + 4.0 * std::cos(alpha));
    const double nu = 0.75 - 0.5 * eta;
    return {
        "RHL1",
        {{"G", {0.0, 0.0, 0.0}},
         {"B", {eta, 0.5, 1.0 - eta}},
         {"B1", {0.5, 1.0 - eta, eta - 1.0}},
         {"F", {0.5, 0.5, 0.0}},
         {"L", {0.5, 0.0, 0.0}},
         {"L1", {0.0, 0.0, -0.5}},
         {"P", {eta, nu, nu}},
         {"P1", {1.0 - nu, 1.0 - nu, 1.0 - eta}},
         {"P2", {nu, nu, eta - 1.0}},
         {"Q", {1.0 - nu, nu, 0.0}},
         {"X", {nu, 0.0, -nu}},
         {"Z", {0.5, 0.5, 0.5}}},
        {{"G", "L", "B1"}, {"B", "Z", "G", "X"}, {"Q", "F", "P1", "Z"}, {"L", "P"}},
    };
  }
  const double eta = 1.0 / (2.0 * std::pow(std::tan(0.5 * alpha), 2.0));
  const double nu = 0.75 - 0.5 * eta;
  return {
      "RHL2",
      {{"G", {0.0, 0.0, 0.0}},
       {"F", {0.5, -0.5, 0.0}},
       {"L", {0.5, 0.0, 0.0}},
       {"P", {1.0 - nu, -nu, 1.0 - nu}},
       {"P1", {nu, nu - 1.0, nu - 1.0}},
       {"Q", {eta, eta, eta}},
       {"Q1", {1.0 - eta, -eta, -eta}},
       {"Z", {0.5, -0.5, 0.5}}},
      {{"G", "P", "Z", "Q", "G", "F", "P1", "Q1", "L", "Z"}},
  };
}

[[nodiscard]] BravaisSpec makeMonoclinicP(double b, double c, double alpha_deg) {
  const double alpha = degToRad(alpha_deg);
  const double eta = (1.0 - (b / c) * std::cos(alpha)) / (2.0 * std::pow(std::sin(alpha), 2.0));
  const double nu = 0.5 - eta * (c / b) * std::cos(alpha);
  return {
      "MCL",
      {{"G", {0.0, 0.0, 0.0}},
       {"A", {0.5, 0.5, 0.0}},
       {"C", {0.0, 0.5, 0.5}},
       {"D", {0.5, 0.0, 0.5}},
       {"D1", {0.5, 0.0, -0.5}},
       {"E", {0.5, 0.5, 0.5}},
       {"H", {0.0, eta, 1.0 - nu}},
       {"H1", {0.0, 1.0 - eta, nu}},
       {"H2", {0.0, eta, -nu}},
       {"M", {0.5, eta, 1.0 - nu}},
       {"M1", {0.5, 1.0 - eta, nu}},
       {"M2", {0.5, eta, -nu}},
       {"X", {0.0, 0.5, 0.0}},
       {"Y", {0.0, 0.0, 0.5}},
       {"Y1", {0.0, 0.0, -0.5}},
       {"Z", {0.5, 0.0, 0.0}}},
      {{"G", "Y", "H", "C", "E", "M1", "A", "X", "H1"}, {"M", "D", "Z"}, {"Y", "D"}},
  };
}

[[nodiscard]] BravaisSpec makeMonoclinicC(double a, double b, double c, double alpha_deg) {
  const double alpha = degToRad(alpha_deg);
  const double zeta = (2.0 - (b / c) * std::cos(alpha)) / (4.0 * std::pow(std::sin(alpha), 2.0));
  const double eta = 0.5 + 2.0 * zeta * (c / b) * std::cos(alpha);
  const double psi = 0.75 - (a * a) / (4.0 * b * b * std::pow(std::sin(alpha), 2.0));
  const double phi = psi + (0.75 - psi) * (b / c) * std::cos(alpha);
  return {
      "MCLC1",
      {{"G", {0.0, 0.0, 0.0}},
       {"N", {0.5, 0.0, 0.0}},
       {"N1", {0.0, -0.5, 0.0}},
       {"F", {1.0 - zeta, 1.0 - zeta, 1.0 - eta}},
       {"F1", {zeta, zeta, eta}},
       {"F2", {-zeta, -zeta, 1.0 - eta}},
       {"I", {phi, 1.0 - phi, 0.5}},
       {"I1", {1.0 - phi, phi - 1.0, 0.5}},
       {"L", {0.5, 0.5, 0.5}},
       {"M", {0.5, 0.0, 0.5}},
       {"X", {1.0 - psi, psi - 1.0, 0.0}},
       {"X1", {psi, 1.0 - psi, 0.0}},
       {"Y", {0.5, 0.5, 0.0}},
       {"Z", {0.0, 0.0, 0.5}}},
      {{"G", "Y", "F", "L", "I"}, {"I1", "Z", "F1"}, {"Y", "X1"}, {"X", "G", "N"}, {"M", "G"}},
  };
}

[[nodiscard]] BravaisSpec makeTriclinicP() {
  return {
      "TRI1a",
      {{"G", {0.0, 0.0, 0.0}},
       {"L", {0.5, 0.5, 0.0}},
       {"M", {0.0, 0.5, 0.5}},
       {"N", {0.5, 0.0, 0.5}},
       {"R", {0.5, 0.5, 0.5}},
       {"X", {0.5, 0.0, 0.0}},
       {"Y", {0.0, 0.5, 0.0}},
       {"Z", {0.0, 0.0, 0.5}}},
      {{"X", "G", "Y"}, {"L", "G", "Z"}, {"N", "G", "M"}, {"R", "G"}},
  };
}

[[nodiscard]] BravaisSpec buildSpec(symmetry::BravaisLattice lattice,
                                    const std::array<double, 6> &params) {
  const double a = params[0];
  const double b = params[1];
  const double c = params[2];
  const double alpha = params[3];

  switch (lattice) {
  case symmetry::BravaisLattice::CubicP:
    return makeCubicP();
  case symmetry::BravaisLattice::CubicF:
    return makeCubicF();
  case symmetry::BravaisLattice::CubicI:
    return makeCubicI();
  case symmetry::BravaisLattice::TetragonalP:
    return makeTetragonalP();
  case symmetry::BravaisLattice::TetragonalI:
    return makeTetragonalI(a, c);
  case symmetry::BravaisLattice::OrthorhombicP:
    return makeOrthorhombicP();
  case symmetry::BravaisLattice::OrthorhombicC:
    return makeOrthorhombicC(a, b);
  case symmetry::BravaisLattice::OrthorhombicI:
    return makeOrthorhombicI(a, b, c);
  case symmetry::BravaisLattice::OrthorhombicF:
    return makeOrthorhombicF(a, b, c);
  case symmetry::BravaisLattice::HexagonalP:
    return makeHexagonalP();
  case symmetry::BravaisLattice::RhombohedralR:
    return makeRhombohedralR(alpha);
  case symmetry::BravaisLattice::MonoclinicP:
    return makeMonoclinicP(b, c, alpha);
  case symmetry::BravaisLattice::MonoclinicC:
    return makeMonoclinicC(a, b, c, alpha);
  case symmetry::BravaisLattice::TriclinicP:
    return makeTriclinicP();
  }
  return makeTriclinicP();
}

[[nodiscard]] double reciprocalDistance(const std::array<double, 3> &k1,
                                        const std::array<double, 3> &k2,
                                        const math::Matrix3<real_t> &recip) noexcept {
  const double df0 = k2[0] - k1[0];
  const double df1 = k2[1] - k1[1];
  const double df2 = k2[2] - k1[2];

  // k_cart = df0 * b1 + df1 * b2 + df2 * b3 (rows of recip are b1, b2, b3).
  const double dx = df0 * static_cast<double>(recip[0][0]) +
                    df1 * static_cast<double>(recip[1][0]) +
                    df2 * static_cast<double>(recip[2][0]);
  const double dy = df0 * static_cast<double>(recip[0][1]) +
                    df1 * static_cast<double>(recip[1][1]) +
                    df2 * static_cast<double>(recip[2][1]);
  const double dz = df0 * static_cast<double>(recip[0][2]) +
                    df1 * static_cast<double>(recip[1][2]) +
                    df2 * static_cast<double>(recip[2][2]);
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

void populateSegmentsAndSamples(KPath &path, const PathChains &chains,
                                const math::Matrix3<real_t> &recip, int points_per_segment) {
  const int n_steps = std::max(1, points_per_segment);
  double cum_dist = 0.0;

  for (size_t chain_idx = 0; chain_idx < chains.size(); ++chain_idx) {
    const auto &chain = chains[chain_idx];
    if (chain.size() < 2) {
      continue;
    }

    for (size_t seg_i = 0; seg_i + 1 < chain.size(); ++seg_i) {
      const std::string &lbl_a = chain[seg_i];
      const std::string &lbl_b = chain[seg_i + 1];
      const auto &pt_a = path.special_points.at(lbl_a);
      const auto &pt_b = path.special_points.at(lbl_b);

      path.segments.push_back({{lbl_a, pt_a}, {lbl_b, pt_b}});

      if (seg_i == 0) {
        if (chain_idx > 0 && !path.tick_positions.empty()) {
          path.tick_positions.back().second += "|" + lbl_a;
        } else {
          path.sampled_kpoints.push_back(pt_a);
          path.cumulative_distances.push_back(cum_dist);
          path.tick_positions.emplace_back(0, lbl_a);
        }
      }

      const double seg_len = reciprocalDistance(pt_a, pt_b, recip);
      for (int s = 1; s <= n_steps; ++s) {
        const double t = static_cast<double>(s) / static_cast<double>(n_steps);
        const std::array<double, 3> kpt = {
            pt_a[0] + t * (pt_b[0] - pt_a[0]),
            pt_a[1] + t * (pt_b[1] - pt_a[1]),
            pt_a[2] + t * (pt_b[2] - pt_a[2]),
        };
        path.sampled_kpoints.push_back(kpt);
        path.cumulative_distances.push_back(cum_dist + t * seg_len);
      }

      cum_dist += seg_len;
      path.tick_positions.emplace_back(path.sampled_kpoints.size() - 1, lbl_b);
    }
  }
}

} // namespace

math::Matrix3<real_t> KPathGenerator::reciprocalLattice(const Cell &cell) {
  // Cell stores a, b, c as rows of latticeVectors().
  // Since A_rows * B_rows^T = 2*pi * I, B_rows = 2*pi * (A_rows^-1)^T.
  const auto &inv = cell.inverseLatticeVectors();
  const real_t two_pi = static_cast<real_t>(2.0 * math::PI);
  math::Vector3<real_t> b1{inv[0][0] * two_pi, inv[1][0] * two_pi, inv[2][0] * two_pi};
  math::Vector3<real_t> b2{inv[0][1] * two_pi, inv[1][1] * two_pi, inv[2][1] * two_pi};
  math::Vector3<real_t> b3{inv[0][2] * two_pi, inv[1][2] * two_pi, inv[2][2] * two_pi};
  return math::Matrix3<real_t>(b1, b2, b3);
}

KPath KPathGenerator::generateForBravais(symmetry::BravaisLattice lattice,
                                         const std::array<double, 6> &lattice_params,
                                         const math::Matrix3<real_t> &reciprocal_lattice,
                                         int points_per_segment) {
  BravaisSpec spec = buildSpec(lattice, lattice_params);
  KPath path;
  path.bravais_lattice = lattice;
  path.extended_label = std::move(spec.extended_label);
  path.special_points = std::move(spec.points);
  populateSegmentsAndSamples(path, spec.chains, reciprocal_lattice, points_per_segment);
  return path;
}

std::expected<KPath, std::string> KPathGenerator::generate(const Cell &cell, int points_per_segment,
                                                           double symprec) {
  if (points_per_segment < 1) {
    return std::unexpected("KPathGenerator::generate: points_per_segment must be >= 1.");
  }

  auto sym_res = symmetry::SymmetryService::analyze(cell, symprec);
  if (!sym_res) {
    return std::unexpected(sym_res.error());
  }

  auto prim_res = symmetry::SymmetryService::findPrimitive(cell, symprec);
  if (!prim_res) {
    return std::unexpected(prim_res.error());
  }

  const auto &raw_params = prim_res->latticeParameters();
  const std::array<double, 6> params = {
      static_cast<double>(raw_params[0]), static_cast<double>(raw_params[1]),
      static_cast<double>(raw_params[2]), static_cast<double>(raw_params[3]),
      static_cast<double>(raw_params[4]), static_cast<double>(raw_params[5]),
  };

  return generateForBravais(sym_res->bravais_lattice, params, reciprocalLattice(*prim_res),
                            points_per_segment);
}

} // namespace correlation::core::kspace
