/**
 * @file VaspProcarParser.cpp
 * @brief Implementation of streaming VASP PROCAR parser with parse-time filtering.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspProcarParser.hpp"

#include "results/parsers/detail/LineScanner.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string toUpperCopy(std::string text) {
  std::ranges::transform(text, text.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::toupper(chr)); });
  return text;
}

struct ProcarDims {
  int nkpts{0};
  int nbands{0};
  int nions{0};
};

[[nodiscard]] std::optional<ProcarDims> parseDimsLine(std::string_view line) {
  if (!line.contains("# of k-points:") || !line.contains("# of bands:") ||
      !line.contains("# of ions:")) {
    return std::nullopt;
  }
  const auto read_after = [&](std::string_view tag) -> std::optional<int> {
    const size_t pos = line.find(tag);
    if (pos == std::string_view::npos) {
      return std::nullopt;
    }
    std::string_view rest = line.substr(pos + tag.size());
    return detail::parseInt(detail::nextToken(rest));
  };
  const auto num_k = read_after("# of k-points:");
  const auto num_b = read_after("# of bands:");
  const auto num_i = read_after("# of ions:");
  if (!num_k || !num_b || !num_i || *num_k <= 0 || *num_b <= 0 || *num_i <= 0) {
    return std::nullopt;
  }
  return ProcarDims{.nkpts = *num_k, .nbands = *num_b, .nions = *num_i};
}

[[nodiscard]] std::string shellOfOrbital(std::string_view label) {
  if (label.empty()) {
    return {};
  }
  if (label == "s") {
    return "s";
  }
  if (label.starts_with('p')) {
    return "p";
  }
  if (label.starts_with('d') || label == "x2-y2" || label == "dx2") {
    return "d";
  }
  if (label.starts_with('f')) {
    return "f";
  }
  return std::string(label);
}

struct FilterPlan {
  std::vector<int> ion_to_slot;
  std::vector<int> kept_ions;
  std::vector<int> orb_to_slot;
  std::vector<std::string> output_labels;
};

[[nodiscard]] bool matchesOrbitalFilter(std::string_view label, const ProjectionFilter &filter) {
  if (filter.orbitals.empty()) {
    return true;
  }
  return std::ranges::find(filter.orbitals, label) != filter.orbitals.end();
}

[[nodiscard]] FilterPlan buildFilterPlan(int nions, const std::vector<std::string> &raw_labels,
                                         const ProjectionFilter &filter) {
  FilterPlan plan{};
  plan.ion_to_slot.assign(static_cast<size_t>(nions), -1);
  if (filter.ions.empty()) {
    for (int idx = 0; idx < nions; ++idx) {
      plan.ion_to_slot[static_cast<size_t>(idx)] = idx;
      plan.kept_ions.push_back(idx);
    }
  } else {
    for (const int ion_idx : filter.ions) {
      if (ion_idx >= 0 && ion_idx < nions && plan.ion_to_slot[static_cast<size_t>(ion_idx)] < 0) {
        plan.ion_to_slot[static_cast<size_t>(ion_idx)] = static_cast<int>(plan.kept_ions.size());
        plan.kept_ions.push_back(ion_idx);
      }
    }
  }

  plan.orb_to_slot.assign(raw_labels.size(), -1);
  for (size_t idx = 0U; idx < raw_labels.size(); ++idx) {
    const std::string key = filter.sum_m ? shellOfOrbital(raw_labels[idx]) : raw_labels[idx];
    if (!matchesOrbitalFilter(key, filter)) {
      continue;
    }
    const auto iter = std::ranges::find(plan.output_labels, key);
    if (iter == plan.output_labels.end()) {
      plan.orb_to_slot[idx] = static_cast<int>(plan.output_labels.size());
      plan.output_labels.push_back(key);
    } else {
      plan.orb_to_slot[idx] = static_cast<int>(std::distance(plan.output_labels.begin(), iter));
    }
  }
  return plan;
}

[[nodiscard]] bool parseKpointLine(std::string_view trimmed, std::array<double, 3> &kpt,
                                   double &weight) {
  const size_t colon = trimmed.find(':');
  const size_t wpos = trimmed.find("weight =");
  if (colon == std::string_view::npos || wpos == std::string_view::npos) {
    return false;
  }
  std::vector<std::string_view> ktoks;
  detail::splitTokens(trimmed.substr(colon + 1U, wpos - colon - 1U), ktoks);
  if (ktoks.size() < 3U) {
    return false;
  }
  const auto kpt_x = detail::parseDouble(ktoks[0]);
  const auto kpt_y = detail::parseDouble(ktoks[1]);
  const auto kpt_z = detail::parseDouble(ktoks[2]);
  std::string_view wrest = trimmed.substr(wpos + 8U);
  const auto kweight = detail::parseDouble(detail::nextToken(wrest));
  if (!kpt_x || !kpt_y || !kpt_z || !kweight) {
    return false;
  }
  kpt = {*kpt_x, *kpt_y, *kpt_z};
  weight = *kweight;
  return true;
}

[[nodiscard]] bool parseBandHeaderLine(std::string_view trimmed, double &energy, double &occ) {
  const size_t epos = trimmed.find("energy");
  const size_t opos = trimmed.find("occ.");
  if (epos == std::string_view::npos || opos == std::string_view::npos) {
    return false;
  }
  std::string_view erest = trimmed.substr(epos + 6U);
  std::string_view orest = trimmed.substr(opos + 4U);
  const auto e_val = detail::parseDouble(detail::nextToken(erest));
  const auto o_val = detail::parseDouble(detail::nextToken(orest));
  if (!e_val || !o_val) {
    return false;
  }
  energy = *e_val;
  occ = *o_val;
  return true;
}

[[nodiscard]] std::vector<std::string> parseOrbitalHeader(std::string_view trimmed) {
  std::vector<std::string_view> toks;
  detail::splitTokens(trimmed, toks);
  std::vector<std::string> labels;
  if (toks.size() < 3U) {
    return labels;
  }
  const size_t end = toks.back() == "tot" ? toks.size() - 1U : toks.size();
  for (size_t idx = 1U; idx < end; ++idx) {
    labels.emplace_back(toks[idx]);
  }
  return labels;
}

void parseIonProjectionBlock(detail::LineScanner &scanner, int nions, const FilterPlan &plan,
                             size_t state_base, std::vector<float> &data) {
  std::string_view line;
  std::vector<std::string_view> toks;
  const size_t n_out_orb = plan.output_labels.size();
  int read_ions = 0;
  while (read_ions < nions && scanner.nextLine(line)) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.empty()) {
      continue;
    }
    detail::splitTokens(trimmed, toks);
    if (toks.size() < 2U) {
      continue;
    }
    const auto ion_1based = detail::parseInt(toks[0]);
    if (!ion_1based.has_value()) {
      break;
    }
    const int ion_idx = *ion_1based - 1;
    ++read_ions;
    if (ion_idx < 0 || ion_idx >= nions) {
      continue;
    }
    const int slot_i = plan.ion_to_slot[static_cast<size_t>(ion_idx)];
    if (slot_i < 0) {
      continue;
    }
    const size_t row_base = state_base + static_cast<size_t>(slot_i) * n_out_orb;
    const size_t max_orb = std::min(plan.orb_to_slot.size(), toks.size() - 1U);
    for (size_t orb = 0U; orb < max_orb; ++orb) {
      const int slot_o = plan.orb_to_slot[orb];
      if (slot_o < 0) {
        continue;
      }
      const auto val = detail::parseDouble(toks[1U + orb]);
      if (val.has_value()) {
        data[row_base + static_cast<size_t>(slot_o)] += static_cast<float>(*val);
      }
    }
  }
}

struct SpinChannelData {
  ProcarDims dims{};
  std::vector<std::array<double, 3>> kpoints;
  std::vector<double> kpoint_weights;
  std::vector<double> eigenvalues;
  std::vector<double> occupations;
  std::vector<float> projections;
};

void handleProcarIonHeader(std::string_view trimmed, detail::LineScanner &scanner,
                           const ProcarDims &dims, const ProjectionFilter &filter,
                           std::optional<FilterPlan> &plan, int current_k, int current_b,
                           SpinChannelData &channel) {
  if (!plan.has_value()) {
    plan = buildFilterPlan(dims.nions, parseOrbitalHeader(trimmed), filter);
  }
  const size_t state_stride = plan->kept_ions.size() * plan->output_labels.size();
  if (channel.projections.empty() && state_stride > 0U) {
    channel.projections.assign(
        static_cast<size_t>(dims.nkpts) * static_cast<size_t>(dims.nbands) * state_stride, 0.0F);
  }
  const size_t state_idx = static_cast<size_t>(current_k) * static_cast<size_t>(dims.nbands) +
                           static_cast<size_t>(current_b);
  parseIonProjectionBlock(scanner, dims.nions, *plan, state_idx * state_stride,
                          channel.projections);
}

[[nodiscard]] std::expected<SpinChannelData, std::string>
parseSpinChannel(detail::LineScanner &scanner, const ProcarDims &dims,
                 const ProjectionFilter &filter, std::optional<FilterPlan> &plan) {
  SpinChannelData channel{};
  channel.dims = dims;
  channel.kpoints.reserve(static_cast<size_t>(dims.nkpts));
  channel.kpoint_weights.reserve(static_cast<size_t>(dims.nkpts));
  channel.eigenvalues.assign(static_cast<size_t>(dims.nkpts) * static_cast<size_t>(dims.nbands),
                             0.0);
  channel.occupations.assign(static_cast<size_t>(dims.nkpts) * static_cast<size_t>(dims.nbands),
                             0.0);

  std::string_view line;
  int current_k = -1;
  int current_b = -1;
  while (true) {
    const size_t line_start = scanner.offset();
    if (!scanner.nextLine(line)) {
      break;
    }
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.empty()) {
      continue;
    }
    if (trimmed.contains("# of k-points:")) {
      scanner.seek(line_start);
      break;
    }
    if (trimmed.starts_with("k-point")) {
      std::array<double, 3> kpt{};
      double weight = 0.0;
      if (parseKpointLine(trimmed, kpt, weight)) {
        ++current_k;
        current_b = -1;
        channel.kpoints.push_back(kpt);
        channel.kpoint_weights.push_back(weight);
      }
    } else if (trimmed.starts_with("band ")) {
      double energy = 0.0;
      double occ = 0.0;
      if (parseBandHeaderLine(trimmed, energy, occ) && current_k >= 0 && current_k < dims.nkpts &&
          ++current_b < dims.nbands) {
        const size_t idx = static_cast<size_t>(current_k) * static_cast<size_t>(dims.nbands) +
                           static_cast<size_t>(current_b);
        channel.eigenvalues[idx] = energy;
        channel.occupations[idx] = occ;
      }
    } else if (trimmed.starts_with("ion ") && current_k >= 0 && current_b >= 0 &&
               current_k < dims.nkpts && current_b < dims.nbands) {
      handleProcarIonHeader(trimmed, scanner, dims, filter, plan, current_k, current_b, channel);
    }
  }
  return channel;
}

} // namespace

bool VaspProcarParser::canParse(const std::filesystem::path &path) const {
  const std::string upper = toUpperCopy(path.filename().string());
  return upper == "PROCAR" || upper.ends_with(".PROCAR") || upper.starts_with("PROCAR.");
}

std::expected<void, std::string> VaspProcarParser::parseInto(const std::filesystem::path &path,
                                                             CalculationResult &target) const {
  return parseInto(path, target, ParseOptions{});
}

std::expected<void, std::string> VaspProcarParser::parseInto(const std::filesystem::path &path,
                                                             CalculationResult &target,
                                                             const ParseOptions &options) const {
  try {
    detail::LineScanner scanner(path);
    std::string_view line;
    std::vector<SpinChannelData> channels;
    std::optional<FilterPlan> plan;

    while (scanner.nextLine(line)) {
      const std::string_view trimmed = detail::trimView(line);
      if (const auto dims = parseDimsLine(trimmed)) {
        auto ch_res = parseSpinChannel(scanner, *dims, options.projection_filter, plan);
        if (!ch_res) {
          return std::unexpected(ch_res.error());
        }
        channels.push_back(std::move(*ch_res));
      }
    }

    if (channels.empty() || !plan.has_value()) {
      return std::unexpected("VaspProcarParser: no valid PROCAR blocks found in " + path.string());
    }

    const int nspins = static_cast<int>(channels.size());
    const ProcarDims dims = channels.front().dims;

    if (target.origin == CodeOrigin::Unknown) {
      target.origin = CodeOrigin::VASP;
    }

    if (!target.bands.has_value()) {
      ElectronicBands bands{};
      bands.num_spins = nspins;
      bands.num_kpoints = dims.nkpts;
      bands.num_bands = dims.nbands;
      bands.fermi_energy_ev = target.fermi_energy_ev.value_or(0.0);
      bands.kpoints = channels.front().kpoints;
      bands.kpoint_weights = channels.front().kpoint_weights;
      for (const auto &channel : channels) {
        bands.eigenvalues_ev.insert(bands.eigenvalues_ev.end(), channel.eigenvalues.begin(),
                                    channel.eigenvalues.end());
        bands.occupations.insert(bands.occupations.end(), channel.occupations.begin(),
                                 channel.occupations.end());
      }
      target.bands = std::move(bands);
    }

    if (!target.projections.has_value()) {
      ProjectionStore store{};
      store.num_spins = nspins;
      store.num_kpoints = dims.nkpts;
      store.num_bands = dims.nbands;
      store.num_ions = static_cast<int>(plan->kept_ions.size());
      store.num_orbitals = static_cast<int>(plan->output_labels.size());
      store.kept_ions = std::move(plan->kept_ions);
      store.orbital_labels = std::move(plan->output_labels);
      const size_t per_channel =
          static_cast<size_t>(dims.nkpts) * static_cast<size_t>(dims.nbands) *
          static_cast<size_t>(store.num_ions) * static_cast<size_t>(store.num_orbitals);
      const size_t total = static_cast<size_t>(nspins) * per_channel;
      store.data.reserve(total);
      for (const auto &channel : channels) {
        if (channel.projections.size() != per_channel) {
          return std::unexpected("VaspProcarParser: spin channel projection size mismatch in " +
                                 path.string());
        }
        store.data.insert(store.data.end(), channel.projections.begin(), channel.projections.end());
      }
      target.projections = std::move(store);
    }
    return {};
  } catch (const std::exception &ex) {
    return std::unexpected(std::string("VaspProcarParser: ") + ex.what());
  }
}

} // namespace correlation::results::parsers
