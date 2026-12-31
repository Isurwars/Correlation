/**
 * @file ActiveLearningSelector.cpp
 * @brief Implementation of ActiveLearningSelector (uncertainty + FPS diversity + deck export).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "simulation/ActiveLearningSelector.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace correlation::simulation {

namespace {

[[nodiscard]] std::vector<double> computeRadialDescriptor(const core::Cell &cell, double r_max,
                                                          std::size_t nbins) {
  std::vector<double> hist(nbins, 0.0);
  const auto &atoms = cell.atoms();
  const std::size_t natoms = atoms.size();
  if (natoms < 2U || r_max <= 0.0 || nbins == 0U) {
    return hist;
  }
  const double inv_dr = static_cast<double>(nbins) / r_max;
  const double r_max_sq = r_max * r_max;
  for (std::size_t idx_a = 0U; idx_a < natoms; ++idx_a) {
    for (std::size_t idx_b = idx_a + 1U; idx_b < natoms; ++idx_b) {
      const auto diff = cell.minimumImage(atoms[idx_b].position() - atoms[idx_a].position());
      const auto dx_val = static_cast<double>(diff.x());
      const auto dy_val = static_cast<double>(diff.y());
      const auto dz_val = static_cast<double>(diff.z());
      const double dist_sq = dx_val * dx_val + dy_val * dy_val + dz_val * dz_val;
      if (dist_sq <= 1e-12 || dist_sq >= r_max_sq) {
        continue;
      }
      const auto bin = std::min(nbins - 1U, static_cast<std::size_t>(std::sqrt(dist_sq) * inv_dr));
      hist[bin] += 1.0;
    }
  }
  double norm_sq = 0.0;
  for (const double val : hist) {
    norm_sq += val * val;
  }
  if (norm_sq > 1e-18) {
    const double inv_norm = 1.0 / std::sqrt(norm_sq);
    for (double &val : hist) {
      val *= inv_norm;
    }
  }
  return hist;
}

[[nodiscard]] double l2DistanceSq(const std::vector<double> &lhs,
                                  const std::vector<double> &rhs) noexcept {
  double sum = 0.0;
  for (std::size_t idx = 0U; idx < lhs.size(); ++idx) {
    const double diff = lhs[idx] - rhs[idx];
    sum += diff * diff;
  }
  return sum;
}

[[nodiscard]] SelectedFrame scoreUncertaintyFrame(std::size_t frame_idx, const core::Cell &cell,
                                                  const mlip::MLIPInterface &model) {
  const mlip::MLIPOutput out = model.evaluate(cell);
  const auto raw_e_var = static_cast<double>(out.energy_variance);
  const double e_var = (std::isfinite(raw_e_var) && raw_e_var > 0.0) ? raw_e_var : 0.0;
  double max_f_var = 0.0;
  for (const real_t fvar : out.force_variances) {
    const auto val = static_cast<double>(fvar);
    if (std::isfinite(val) && val > max_f_var) {
      max_f_var = val;
    }
  }
  const double inv_natoms = 1.0 / static_cast<double>(std::max<std::size_t>(1U, cell.atomCount()));
  double score = std::sqrt(max_f_var) + (std::sqrt(e_var) * inv_natoms);
  if (score <= 0.0) {
    for (const auto &force : out.forces) {
      const auto fx_val = static_cast<double>(force.x());
      const auto fy_val = static_cast<double>(force.y());
      const auto fz_val = static_cast<double>(force.z());
      const double f_mag = std::sqrt(fx_val * fx_val + fy_val * fy_val + fz_val * fz_val);
      if (std::isfinite(f_mag)) {
        score = std::max(score, f_mag);
      }
    }
  }
  return SelectedFrame{.frame_index = frame_idx,
                       .score = score,
                       .energy_variance = e_var,
                       .max_force_variance = max_f_var};
}

[[nodiscard]] std::vector<SelectedFrame> selectFpsFrames(const core::Trajectory &trajectory,
                                                         const ActiveLearningOptions &options,
                                                         std::vector<double> &all_scores) {
  const std::size_t nframes = trajectory.getFrameCount();
  std::vector<std::vector<double>> descriptors(nframes);
  for (std::size_t idx = 0U; idx < nframes; ++idx) {
    descriptors[idx] = computeRadialDescriptor(trajectory.getFrames()[idx],
                                               options.descriptor_r_max, options.descriptor_bins);
  }

  const std::size_t target = std::min(options.num_select, nframes);
  std::vector<bool> chosen(nframes, false);
  std::vector<double> min_dist_sq(nframes, std::numeric_limits<double>::infinity());
  std::vector<SelectedFrame> selected;
  selected.reserve(target);
  all_scores.assign(nframes, 0.0);

  std::size_t next_idx = 0U;
  for (std::size_t pick = 0U; pick < target; ++pick) {
    chosen[next_idx] = true;
    const double score = (pick == 0U) ? 1.0 : std::sqrt(std::max(0.0, min_dist_sq[next_idx]));
    all_scores[next_idx] = score;
    selected.push_back(SelectedFrame{.frame_index = next_idx, .score = score});

    std::size_t best_cand = 0U;
    double best_dist = -1.0;
    for (std::size_t idx = 0U; idx < nframes; ++idx) {
      if (chosen[idx]) {
        continue;
      }
      const double dist_sq = l2DistanceSq(descriptors[idx], descriptors[next_idx]);
      min_dist_sq[idx] = std::min(min_dist_sq[idx], dist_sq);
      if (min_dist_sq[idx] > best_dist) {
        best_dist = min_dist_sq[idx];
        best_cand = idx;
      }
    }
    if (best_dist < 0.0) {
      break;
    }
    next_idx = best_cand;
  }
  return selected;
}

[[nodiscard]] std::string formatFrameDirName(std::size_t frame_idx) {
  std::ostringstream oss;
  oss << "frame_" << std::setw(4) << std::setfill('0') << frame_idx;
  return oss.str();
}

} // namespace

std::expected<ActiveLearningResult, std::string>
ActiveLearningSelector::select(const core::Trajectory &trajectory, const mlip::MLIPInterface *model,
                               const ActiveLearningOptions &options) {
  const std::size_t nframes = trajectory.getFrameCount();
  if (nframes == 0U) {
    return std::unexpected("ActiveLearningSelector: trajectory has zero frames.");
  }
  if (options.num_select == 0U) {
    return std::unexpected("ActiveLearningSelector: num_select must be >= 1.");
  }

  ActiveLearningResult result;
  if (options.strategy == SelectionStrategy::CommitteeUncertainty) {
    if (model == nullptr) {
      return std::unexpected(
          "ActiveLearningSelector: CommitteeUncertainty requires a non-null MLIPInterface.");
    }
    std::vector<SelectedFrame> ranked;
    ranked.reserve(nframes);
    result.all_scores.resize(nframes, 0.0);
    for (std::size_t idx = 0U; idx < nframes; ++idx) {
      const SelectedFrame entry = scoreUncertaintyFrame(idx, trajectory.getFrames()[idx], *model);
      result.all_scores[idx] = entry.score;
      if (entry.score >= options.min_score_threshold) {
        ranked.push_back(entry);
      }
    }
    std::ranges::stable_sort(ranked, [](const SelectedFrame &lhs, const SelectedFrame &rhs) {
      return lhs.score > rhs.score;
    });
    const std::size_t keep = std::min(options.num_select, ranked.size());
    result.selected.assign(ranked.begin(), ranked.begin() + static_cast<std::ptrdiff_t>(keep));
  } else {
    result.selected = selectFpsFrames(trajectory, options, result.all_scores);
  }

  for (const auto &entry : result.selected) {
    result.selected_trajectory.addFrame(trajectory.getFrames()[entry.frame_index]);
  }
  return result;
}

std::expected<std::vector<std::string>, std::string> ActiveLearningSelector::exportDecks(
    const core::Trajectory &trajectory, const std::vector<SelectedFrame> &selected,
    const std::filesystem::path &output_dir, const ActiveLearningOptions &options) {
  if (selected.empty()) {
    return std::unexpected("ActiveLearningSelector: no selected frames to export.");
  }
  if (output_dir.empty()) {
    return std::unexpected("ActiveLearningSelector: output directory is empty.");
  }

  std::vector<std::string> subdirs;
  subdirs.reserve(selected.size());
  const auto &frames = trajectory.getFrames();

  for (const auto &entry : selected) {
    if (entry.frame_index >= frames.size()) {
      return std::unexpected("ActiveLearningSelector: selected frame_index out of range.");
    }
    const std::string dirname = formatFrameDirName(entry.frame_index);
    std::expected<decks::InputDeck, std::string> deck_res;
    if (options.deck_code == ActiveLearningDeckCode::VASP) {
      decks::VaspDeckSpec spec = options.vasp_spec;
      spec.preset = decks::VaspPreset::Static;
      deck_res = decks::VaspDeckGenerator::generate(frames[entry.frame_index], spec);
    } else {
      decks::CastepDeckSpec spec = options.castep_spec;
      spec.preset = decks::CastepPreset::SinglePoint;
      deck_res = decks::CastepDeckGenerator::generate(frames[entry.frame_index], spec);
    }
    if (!deck_res.has_value()) {
      return std::unexpected(deck_res.error());
    }
    if (const auto write_res = deck_res->writeToDirectory(output_dir / dirname);
        !write_res.has_value()) {
      return std::unexpected(write_res.error());
    }
    subdirs.push_back(dirname);
  }
  return subdirs;
}

} // namespace correlation::simulation
