/**
 * @file CastepMagresParser.cpp
 * @brief Implementation of CASTEP `.magres` NMR parser with Haeberlen & EFG tensor invariants.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepMagresParser.hpp"

#include "results/parsers/detail/LineScanner.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <map>
#include <numbers>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::array<double, 3>
symmetricEigenvalues3x3(const std::array<std::array<double, 3>, 3> &tensor) noexcept {
  const double a00 = tensor[0][0];
  const double a11 = tensor[1][1];
  const double a22 = tensor[2][2];
  const double a01 = 0.5 * (tensor[0][1] + tensor[1][0]);
  const double a02 = 0.5 * (tensor[0][2] + tensor[2][0]);
  const double a12 = 0.5 * (tensor[1][2] + tensor[2][1]);

  const double p1 = a01 * a01 + a02 * a02 + a12 * a12;
  if (p1 < 1e-30) {
    return {a00, a11, a22};
  }
  const double trace_avg = (a00 + a11 + a22) / 3.0;
  const double b00 = a00 - trace_avg;
  const double b11 = a11 - trace_avg;
  const double b22 = a22 - trace_avg;
  const double p2 = b00 * b00 + b11 * b11 + b22 * b22 + 2.0 * p1;
  const double scale = std::sqrt(p2 / 6.0);
  const double inv_p = 1.0 / scale;

  const double c00 = b00 * inv_p;
  const double c11 = b11 * inv_p;
  const double c22 = b22 * inv_p;
  const double c01 = a01 * inv_p;
  const double c02 = a02 * inv_p;
  const double c12 = a12 * inv_p;

  const double det_b =
      c00 * (c11 * c22 - c12 * c12) - c01 * (c01 * c22 - c12 * c02) + c02 * (c01 * c12 - c11 * c02);
  const double half_det = std::clamp(0.5 * det_b, -1.0, 1.0);
  const double phi = std::acos(half_det) / 3.0;

  const double eig1 = trace_avg + 2.0 * scale * std::cos(phi);
  const double eig3 = trace_avg + 2.0 * scale * std::cos(phi + (2.0 * std::numbers::pi / 3.0));
  const double eig2 = 3.0 * trace_avg - eig1 - eig3;
  return {eig1, eig2, eig3};
}

void computeShieldingInvariants(const std::array<std::array<double, 3>, 3> &tensor,
                                NmrAtomData &atom) noexcept {
  atom.shielding_tensor = tensor;
  auto evals = symmetricEigenvalues3x3(tensor);
  const double iso = (evals[0] + evals[1] + evals[2]) / 3.0;
  std::ranges::sort(
      evals, [iso](double lhs, double rhs) { return std::abs(lhs - iso) < std::abs(rhs - iso); });
  const double s_yy = evals[0];
  const double s_xx = evals[1];
  const double s_zz = evals[2];
  atom.shielding_iso = iso;
  atom.shielding_aniso = s_zz - 0.5 * (s_xx + s_yy);
  const double zeta = s_zz - iso;
  atom.shielding_asym = std::abs(zeta) > 1e-12 ? (s_yy - s_xx) / zeta : 0.0;
}

void computeEfgInvariants(const std::array<std::array<double, 3>, 3> &tensor,
                          NmrAtomData &atom) noexcept {
  atom.efg_tensor = tensor;
  auto evals = symmetricEigenvalues3x3(tensor);
  std::ranges::sort(evals, [](double lhs, double rhs) { return std::abs(lhs) < std::abs(rhs); });
  const double vxx = evals[0];
  const double vyy = evals[1];
  const double vzz = evals[2];
  atom.efg_vzz = vzz;
  atom.efg_asym = std::abs(vzz) > 1e-12 ? (vxx - vyy) / vzz : 0.0;
}

[[nodiscard]] std::optional<std::array<std::array<double, 3>, 3>>
parseFlatTensor9(const std::vector<std::string_view> &toks, size_t start_idx) {
  if (toks.size() < start_idx + 9U) {
    return std::nullopt;
  }
  std::array<std::array<double, 3>, 3> mat{};
  for (size_t idx = 0U; idx < 9U; ++idx) {
    const auto val = detail::parseDouble(toks[start_idx + idx]);
    if (!val.has_value()) {
      return std::nullopt;
    }
    mat.at(idx / 3U).at(idx % 3U) = *val;
  }
  return mat;
}

enum class MagresSection : uint8_t { None, Atoms, Magres };

struct MagresState {
  NmrData nmr{};
  std::map<std::pair<std::string, int>, size_t> atom_lookup;
  MagresSection section{MagresSection::None};

  NmrAtomData &getOrCreateAtom(const std::string &species, int sp_idx) {
    const auto key = std::make_pair(species, sp_idx);
    const auto iter = atom_lookup.find(key);
    if (iter != atom_lookup.end()) {
      return nmr.atoms[iter->second];
    }
    const size_t pos = nmr.atoms.size();
    atom_lookup[key] = pos;
    NmrAtomData entry{};
    entry.species = species;
    entry.atom_index = static_cast<int>(pos);
    nmr.atoms.push_back(std::move(entry));
    return nmr.atoms.back();
  }
};

void processMagresTensorLine(const std::vector<std::string_view> &toks, MagresState &state) {
  if (toks[0] == "units") {
    if (toks[1] == "ms") {
      state.nmr.shielding_units = std::string(toks[2]);
    } else if (toks[1] == "efg") {
      state.nmr.efg_units = std::string(toks[2]);
    }
    return;
  }
  if ((toks[0] != "ms" && toks[0] != "efg") || toks.size() < 12U) {
    return;
  }
  const auto sp_idx = detail::parseInt(toks[2]);
  const auto tensor = parseFlatTensor9(toks, 3U);
  if (!sp_idx || !tensor) {
    return;
  }
  auto &atom = state.getOrCreateAtom(std::string(toks[1]), *sp_idx);
  if (toks[0] == "ms") {
    computeShieldingInvariants(*tensor, atom);
  } else {
    computeEfgInvariants(*tensor, atom);
  }
}

void processMagresLine(std::string_view trimmed, MagresState &state) {
  if (trimmed.empty() || trimmed.starts_with('#')) {
    return;
  }
  if (trimmed == "[atoms]") {
    state.section = MagresSection::Atoms;
    return;
  }
  if (trimmed == "[magres]") {
    state.section = MagresSection::Magres;
    return;
  }
  if (trimmed == "[/atoms]" || trimmed == "[/magres]") {
    state.section = MagresSection::None;
    return;
  }
  std::vector<std::string_view> toks;
  detail::splitTokens(trimmed, toks);
  if (toks.size() < 3U) {
    return;
  }
  if (state.section == MagresSection::Atoms && toks[0] == "atom" && toks.size() >= 7U) {
    if (const auto sp_idx = detail::parseInt(toks[3])) {
      (void)state.getOrCreateAtom(std::string(toks[1]), *sp_idx);
    }
  } else if (state.section == MagresSection::Magres) {
    processMagresTensorLine(toks, state);
  }
}

} // namespace

bool CastepMagresParser::canParse(const std::filesystem::path &path) const {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return ext == ".magres";
}

std::expected<void, std::string> CastepMagresParser::parseInto(const std::filesystem::path &path,
                                                               CalculationResult &target) const {
  try {
    detail::LineScanner scanner(path);
    MagresState state{};
    std::string_view raw_line;
    while (scanner.nextLine(raw_line)) {
      processMagresLine(detail::trimView(raw_line), state);
    }
    if (state.nmr.atoms.empty()) {
      return std::unexpected("CastepMagresParser: no NMR tensors found in " + path.string());
    }
    if (target.origin == CodeOrigin::Unknown) {
      target.origin = CodeOrigin::CASTEP;
    }
    if (!target.nmr.has_value()) {
      target.nmr = std::move(state.nmr);
    }
    return {};
  } catch (const std::exception &ex) {
    return std::unexpected(std::string("CastepMagresParser: ") + ex.what());
  }
}

} // namespace correlation::results::parsers
