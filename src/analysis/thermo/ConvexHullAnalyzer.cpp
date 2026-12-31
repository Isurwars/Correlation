/**
 * @file ConvexHullAnalyzer.cpp
 * @brief Exact simplex-based lower convex hull solver for 1-4 component phase diagrams.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/ConvexHullAnalyzer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>

namespace correlation::analysis::thermo {

namespace {

constexpr std::size_t MAX_DIM = 4U;
using VecD = std::array<double, MAX_DIM>;
using MatD = std::array<VecD, MAX_DIM>;

struct NormalizedPhase {
  std::size_t orig_idx{0U};
  VecD frac{};
  double energy_per_atom{0.0};
  double form_energy{0.0};
};

struct HullEval {
  double hull_energy{std::numeric_limits<double>::infinity()};
  std::array<std::size_t, MAX_DIM> simplex_verts{};
  VecD weights{};
  std::size_t simplex_size{0U};
};

[[nodiscard]] bool solveLinearSystem(MatD mat, VecD rhs, std::size_t dim, VecD &sol) noexcept {
  for (std::size_t col = 0U; col < dim; ++col) {
    std::size_t pivot = col;
    double best = std::abs(mat.at(col).at(col));
    for (std::size_t row = col + 1U; row < dim; ++row) {
      if (std::abs(mat.at(row).at(col)) > best) {
        best = std::abs(mat.at(row).at(col));
        pivot = row;
      }
    }
    if (best < 1e-13) {
      return false;
    }
    if (pivot != col) {
      std::swap(mat.at(col), mat.at(pivot));
      std::swap(rhs.at(col), rhs.at(pivot));
    }
    const double inv_diag = 1.0 / mat.at(col).at(col);
    for (std::size_t row = col + 1U; row < dim; ++row) {
      const double factor = mat.at(row).at(col) * inv_diag;
      for (std::size_t idx = col; idx < dim; ++idx) {
        mat.at(row).at(idx) -= factor * mat.at(col).at(idx);
      }
      rhs.at(row) -= factor * rhs.at(col);
    }
  }
  for (std::size_t rev = dim; rev > 0U; --rev) {
    const std::size_t row = rev - 1U;
    double sum = rhs.at(row);
    for (std::size_t idx = row + 1U; idx < dim; ++idx) {
      sum -= mat.at(row).at(idx) * sol.at(idx);
    }
    sol.at(row) = sum / mat.at(row).at(row);
  }
  return true;
}

void testSimplex(const std::vector<NormalizedPhase> &phases,
                 const std::array<std::size_t, MAX_DIM> &verts, std::size_t dim,
                 const VecD &target_frac, HullEval &best) noexcept {
  MatD mat{};
  for (std::size_t row = 0U; row < dim; ++row) {
    for (std::size_t col = 0U; col < dim; ++col) {
      mat.at(row).at(col) = phases[verts.at(col)].frac.at(row);
    }
  }
  VecD weights{};
  if (!solveLinearSystem(mat, target_frac, dim, weights)) {
    return;
  }
  double hull_e = 0.0;
  for (std::size_t col = 0U; col < dim; ++col) {
    if (weights.at(col) < -1e-9 || !std::isfinite(weights.at(col))) {
      return;
    }
    hull_e += weights.at(col) * phases[verts.at(col)].form_energy;
  }
  if (hull_e < best.hull_energy) {
    best.hull_energy = hull_e;
    best.simplex_verts = verts;
    best.weights = weights;
    best.simplex_size = dim;
  }
}

[[nodiscard]] HullEval evaluatePointOnHull(const std::vector<NormalizedPhase> &phases,
                                           const std::vector<std::size_t> &candidates,
                                           std::size_t dim, const VecD &target_frac) noexcept {
  HullEval best{};
  if (dim == 0U || candidates.size() < dim) {
    return best;
  }
  std::array<std::size_t, MAX_DIM> comb{};
  std::array<std::size_t, MAX_DIM> verts{};
  for (std::size_t idx = 0U; idx < dim; ++idx) {
    comb.at(idx) = idx;
  }
  while (true) {
    for (std::size_t idx = 0U; idx < dim; ++idx) {
      verts.at(idx) = candidates[comb.at(idx)];
    }
    testSimplex(phases, verts, dim, target_frac, best);

    std::size_t pos = dim;
    while (pos > 0U && comb.at(pos - 1U) == candidates.size() - dim + (pos - 1U)) {
      --pos;
    }
    if (pos == 0U) {
      break;
    }
    ++comb.at(pos - 1U);
    for (std::size_t next = pos; next < dim; ++next) {
      comb.at(next) = comb.at(next - 1U) + 1U;
    }
  }
  return best;
}

[[nodiscard]] std::expected<std::vector<std::string>, std::string>
collectElements(const std::vector<PhaseEntry> &entries) {
  std::set<std::string> elem_set;
  for (const auto &entry : entries) {
    if (entry.composition.empty()) {
      return std::unexpected("ConvexHullAnalyzer: entry '" + entry.name +
                             "' has empty composition.");
    }
    for (const auto &[sym, count] : entry.composition) {
      if (!std::isfinite(count) || count < 0.0) {
        return std::unexpected("ConvexHullAnalyzer: negative or non-finite count for element " +
                               sym);
      }
      if (count > 0.0) {
        elem_set.insert(sym);
      }
    }
  }
  if (elem_set.empty() || elem_set.size() > MAX_DIM) {
    return std::unexpected("ConvexHullAnalyzer: supports 1 to 4 unique elements (got " +
                           std::to_string(elem_set.size()) + ").");
  }
  return std::vector<std::string>(elem_set.begin(), elem_set.end());
}

[[nodiscard]] std::expected<std::vector<std::size_t>, std::string>
findElementalReferences(const std::vector<NormalizedPhase> &phases,
                        const std::vector<std::string> &elements) {
  const std::size_t dim = elements.size();
  std::vector<std::size_t> ref_indices(dim, phases.size());
  for (std::size_t idx = 0U; idx < phases.size(); ++idx) {
    for (std::size_t elem = 0U; elem < dim; ++elem) {
      if (std::abs(phases[idx].frac.at(elem) - 1.0) < 1e-10 &&
          (ref_indices[elem] == phases.size() ||
           phases[idx].energy_per_atom < phases[ref_indices[elem]].energy_per_atom)) {
        ref_indices[elem] = idx;
      }
    }
  }
  for (std::size_t elem = 0U; elem < dim; ++elem) {
    if (ref_indices[elem] == phases.size()) {
      return std::unexpected("ConvexHullAnalyzer: missing pure elemental reference for '" +
                             elements[elem] + "'.");
    }
  }
  return ref_indices;
}

[[nodiscard]] std::vector<std::size_t>
buildStableCandidates(const std::vector<NormalizedPhase> &phases,
                      const std::vector<std::size_t> &ref_indices, std::size_t dim) {
  std::vector<std::size_t> hull_verts = ref_indices;
  std::vector<std::size_t> order;
  order.reserve(phases.size());
  for (std::size_t idx = 0U; idx < phases.size(); ++idx) {
    if (phases[idx].form_energy < -1e-12) {
      order.push_back(idx);
    }
  }
  std::ranges::sort(order, [&](std::size_t lhs, std::size_t rhs) {
    return phases[lhs].form_energy < phases[rhs].form_energy;
  });

  for (const std::size_t cand : order) {
    const HullEval eval = evaluatePointOnHull(phases, hull_verts, dim, phases[cand].frac);
    if (phases[cand].form_energy < eval.hull_energy - 1e-11) {
      hull_verts.push_back(cand);
      // Prune vertices that became strictly above the expanded hull.
      std::vector<std::size_t> pruned;
      pruned.reserve(hull_verts.size());
      for (const std::size_t vert : hull_verts) {
        const HullEval check = evaluatePointOnHull(phases, hull_verts, dim, phases[vert].frac);
        if (phases[vert].form_energy <= check.hull_energy + 1e-10) {
          pruned.push_back(vert);
        }
      }
      hull_verts = std::move(pruned);
    }
  }
  return hull_verts;
}

[[nodiscard]] std::expected<std::vector<NormalizedPhase>, std::string>
normalizeEntries(const std::vector<PhaseEntry> &entries, const std::vector<std::string> &elements) {
  const std::size_t dim = elements.size();
  std::vector<NormalizedPhase> phases(entries.size());
  for (std::size_t idx = 0U; idx < entries.size(); ++idx) {
    double total_atoms = 0.0;
    for (const auto &[sym, cnt] : entries[idx].composition) {
      total_atoms += cnt;
    }
    if (total_atoms <= 0.0 || !std::isfinite(entries[idx].total_energy_ev)) {
      return std::unexpected("ConvexHullAnalyzer: invalid stoichiometry or energy in '" +
                             entries[idx].name + "'.");
    }
    phases[idx].orig_idx = idx;
    phases[idx].energy_per_atom = entries[idx].total_energy_ev / total_atoms;
    for (std::size_t elem = 0U; elem < dim; ++elem) {
      const auto iter = entries[idx].composition.find(elements[elem]);
      phases[idx].frac.at(elem) =
          (iter != entries[idx].composition.end()) ? (iter->second / total_atoms) : 0.0;
    }
  }
  return phases;
}

[[nodiscard]] HullPhaseResult buildPhaseResult(const std::vector<PhaseEntry> &entries,
                                               const NormalizedPhase &phase, const HullEval &eval,
                                               double stability_tol_ev) {
  const bool valid_hull = std::isfinite(eval.hull_energy);
  const double e_above = valid_hull ? std::max(0.0, phase.form_energy - eval.hull_energy)
                                    : std::numeric_limits<double>::infinity();
  const bool stable = valid_hull && (e_above <= stability_tol_ev);
  HullPhaseResult res{};
  res.name = entries[phase.orig_idx].name;
  res.composition = entries[phase.orig_idx].composition;
  res.energy_per_atom_ev = phase.energy_per_atom;
  res.formation_energy_ev_per_atom = phase.form_energy;
  res.energy_above_hull_ev_per_atom = e_above;
  res.is_stable = stable;
  if (stable) {
    res.decomposition[res.name] = 1.0;
  } else if (valid_hull) {
    double weight_sum = 0.0;
    for (std::size_t col = 0U; col < eval.simplex_size; ++col) {
      if (eval.weights.at(col) > 1e-8) {
        const std::string &vname = entries[eval.simplex_verts.at(col)].name;
        res.decomposition[vname] += eval.weights.at(col);
        weight_sum += eval.weights.at(col);
      }
    }
    if (weight_sum > 1e-12) {
      for (auto &[phase_name, frac] : res.decomposition) {
        frac /= weight_sum;
      }
    }
  }
  return res;
}

} // namespace

std::expected<ConvexHullResult, std::string>
ConvexHullAnalyzer::analyze(const std::vector<PhaseEntry> &entries, double stability_tol_ev) {
  if (entries.empty()) {
    return std::unexpected("ConvexHullAnalyzer: entries list is empty.");
  }
  if (!std::isfinite(stability_tol_ev) || stability_tol_ev < 0.0) {
    return std::unexpected("ConvexHullAnalyzer: stability_tol_ev must be finite and >= 0.");
  }
  const auto elems_res = collectElements(entries);
  if (!elems_res.has_value()) {
    return std::unexpected(elems_res.error());
  }
  const std::vector<std::string> &elements = elems_res.value();
  const std::size_t dim = elements.size();

  auto phases_res = normalizeEntries(entries, elements);
  if (!phases_res.has_value()) {
    return std::unexpected(phases_res.error());
  }
  std::vector<NormalizedPhase> &phases = phases_res.value();

  const auto ref_res = findElementalReferences(phases, elements);
  if (!ref_res.has_value()) {
    return std::unexpected(ref_res.error());
  }
  const std::vector<std::size_t> &ref_indices = ref_res.value();

  ConvexHullResult out{};
  out.elements = elements;
  for (std::size_t elem = 0U; elem < dim; ++elem) {
    out.reference_energies_ev_per_atom[elements[elem]] = phases[ref_indices[elem]].energy_per_atom;
  }

  for (auto &phase : phases) {
    double ref_e = 0.0;
    for (std::size_t elem = 0U; elem < dim; ++elem) {
      ref_e += phase.frac.at(elem) * phases[ref_indices[elem]].energy_per_atom;
    }
    phase.form_energy = phase.energy_per_atom - ref_e;
  }

  const std::vector<std::size_t> hull_verts = buildStableCandidates(phases, ref_indices, dim);
  out.entries.resize(entries.size());

  for (std::size_t idx = 0U; idx < entries.size(); ++idx) {
    const HullEval eval = evaluatePointOnHull(phases, hull_verts, dim, phases[idx].frac);
    out.entries[idx] = buildPhaseResult(entries, phases[idx], eval, stability_tol_ev);
    if (out.entries[idx].is_stable) {
      out.stable_indices.push_back(idx);
    }
  }
  return out;
}

} // namespace correlation::analysis::thermo
