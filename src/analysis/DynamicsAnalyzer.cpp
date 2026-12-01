/**
 * @file DynamicsAnalyzer.cpp
 * @brief Implementation of VACF, VDOS, and MSD analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */
#include "analysis/DynamicsAnalyzer.hpp"
#include "math/Constants.hpp"
#include "math/FFTUtils.hpp"
#include "math/LinearAlgebra.hpp"
#include "math/Precision.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <span>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <utility>

namespace correlation::analysis {

namespace {

[[nodiscard]] double evaluateVdosWindow(size_t frame_idx, size_t num_frames,
                                        VDOSWindowType window_type) noexcept {
  if (num_frames <= 1 || window_type == VDOSWindowType::None) {
    return 1.0;
  }
  const double ratio = static_cast<double>(frame_idx) / static_cast<double>(num_frames - 1);
  switch (window_type) {
  case VDOSWindowType::Hann:
    return 0.5 * (1.0 + std::cos(correlation::math::PI * ratio));
  case VDOSWindowType::Blackman:
    return 0.42 + 0.5 * std::cos(correlation::math::PI * ratio) +
           0.08 * std::cos(correlation::math::TWO_PI * ratio);
  case VDOSWindowType::Gaussian: {
    const double scaled = 3.0 * ratio;
    return std::exp(-0.5 * scaled * scaled);
  }
  case VDOSWindowType::None:
  default:
    return 1.0;
  }
}

[[nodiscard]] size_t computeEvenPaddedFFTSize(size_t num_frames, size_t zero_pad_factor) noexcept {
  const size_t pad_mult = std::max<size_t>(1, zero_pad_factor);
  const size_t min_sym_len = (num_frames > 1) ? (2 * num_frames - 2) : 2;
  const auto target = std::max<size_t>(
      {static_cast<size_t>(2048), min_sym_len, static_cast<size_t>(2) * pad_mult * num_frames});
  size_t fft_len = correlation::math::findNextGoodFFTSize(target);
  if ((fft_len % 2) != 0) {
    fft_len *= 2;
  }
  return fft_len;
}

/// Per-frame center-of-mass track (position drift or velocity) in O(T) memory.
struct ComTrack {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
};

struct ElementMassLayout {
  std::vector<std::string> symbols;
  std::vector<size_t> atom_elem_idx;
  std::vector<size_t> counts;
  std::vector<double> masses;
  double total_mass{0.0};
};

[[nodiscard]] ElementMassLayout
buildElementMassLayout(const std::vector<correlation::core::Atom> &ref_atoms) {
  ElementMassLayout layout;
  const size_t num_atoms = ref_atoms.size();
  layout.atom_elem_idx.resize(num_atoms);
  std::map<std::string, size_t> elem_to_idx;

  for (size_t atom_idx = 0; atom_idx < num_atoms; ++atom_idx) {
    const std::string &sym = ref_atoms[atom_idx].element().symbol;
    auto [elem_it, inserted] = elem_to_idx.emplace(sym, layout.symbols.size());
    if (inserted) {
      layout.symbols.push_back(sym);
      layout.counts.push_back(0);
      double mass = 1.0;
      if (const auto m_opt = correlation::physics::findAtomicMass(sym);
          m_opt.has_value() && *m_opt > static_cast<real_t>(0.0)) {
        mass = static_cast<double>(*m_opt);
      }
      layout.masses.push_back(mass);
    }
    layout.atom_elem_idx[atom_idx] = elem_it->second;
    layout.counts[elem_it->second]++;
    layout.total_mass += layout.masses[elem_it->second];
  }
  return layout;
}

/// Zero-allocation double-precision FFT autocorrelation accumulating into out_accum[0..lag_len).
void autocorrelateAccumulate(std::span<const double> signal,
                             std::vector<std::complex<double>> &workspace,
                             std::span<double> out_accum) {
  const size_t num_pts = signal.size();
  if (num_pts == 0 || out_accum.empty()) {
    return;
  }

  const size_t fft_len = correlation::math::findNextGoodFFTSize(2 * num_pts - 1);
  workspace.assign(fft_len, {0.0, 0.0});
  for (size_t i = 0; i < num_pts; ++i) {
    workspace[i] = {signal[i], 0.0};
  }

  correlation::math::computeFFT(workspace, false);
  for (size_t i = 0; i < fft_len; ++i) {
    const double re_val = workspace[i].real();
    const double im_val = workspace[i].imag();
    workspace[i] = {re_val * re_val + im_val * im_val, 0.0};
  }
  correlation::math::computeFFT(workspace, true);

  const size_t count = std::min(out_accum.size(), num_pts);
  for (size_t lag = 0; lag < count; ++lag) {
    out_accum[lag] += workspace[lag].real();
  }
}

struct FrameWindow {
  size_t start_frame;
  size_t num_frames;
  size_t num_atoms;
};

[[nodiscard]] ComTrack computeComDriftTrack(const std::vector<correlation::core::Cell> &frames,
                                            FrameWindow window, const ElementMassLayout &layout) {
  ComTrack com{
      .x = std::vector<double>(window.num_frames, 0.0),
      .y = std::vector<double>(window.num_frames, 0.0),
      .z = std::vector<double>(window.num_frames, 0.0),
  };
  if (window.num_atoms <= 1 || layout.total_mass <= 0.0) {
    return com;
  }

  const double inv_total_mass = 1.0 / layout.total_mass;
  std::vector<double> step_x(window.num_frames, 0.0);
  std::vector<double> step_y(window.num_frames, 0.0);
  std::vector<double> step_z(window.num_frames, 0.0);

  constexpr size_t K_FRAME_GRAIN_SIZE = 64;
  tbb::parallel_for(
      tbb::blocked_range<size_t>(1, window.num_frames, K_FRAME_GRAIN_SIZE),
      [&](const tbb::blocked_range<size_t> &range) {
        for (size_t frame_idx = range.begin(); frame_idx != range.end(); ++frame_idx) {
          const size_t traj_frame = window.start_frame + frame_idx;
          const auto &curr_frame = frames[traj_frame];
          const auto &curr_atoms = curr_frame.atoms();
          const auto &prev_atoms = frames[traj_frame - 1].atoms();
          const bool use_pbc = (curr_frame.volume() > static_cast<real_t>(1e-9));

          double dx_sum = 0.0;
          double dy_sum = 0.0;
          double dz_sum = 0.0;
          for (size_t atom_idx = 0; atom_idx < window.num_atoms; ++atom_idx) {
            const double mass = layout.masses[layout.atom_elem_idx[atom_idx]];
            const auto raw_delta =
                curr_atoms[atom_idx].position() - prev_atoms[atom_idx].position();
            const auto min_delta = use_pbc ? curr_frame.minimumImage(raw_delta) : raw_delta;
            dx_sum += static_cast<double>(min_delta.x()) * mass;
            dy_sum += static_cast<double>(min_delta.y()) * mass;
            dz_sum += static_cast<double>(min_delta.z()) * mass;
          }
          step_x[frame_idx] = dx_sum * inv_total_mass;
          step_y[frame_idx] = dy_sum * inv_total_mass;
          step_z[frame_idx] = dz_sum * inv_total_mass;
        }
      });

  for (size_t frame_idx = 1; frame_idx < window.num_frames; ++frame_idx) {
    com.x[frame_idx] = com.x[frame_idx - 1] + step_x[frame_idx];
    com.y[frame_idx] = com.y[frame_idx - 1] + step_y[frame_idx];
    com.z[frame_idx] = com.z[frame_idx - 1] + step_z[frame_idx];
  }
  return com;
}

[[nodiscard]] ComTrack computeComVelocityTrack(const std::vector<correlation::core::Cell> &frames,
                                               FrameWindow window,
                                               const ElementMassLayout &layout) {
  ComTrack com{
      .x = std::vector<double>(window.num_frames, 0.0),
      .y = std::vector<double>(window.num_frames, 0.0),
      .z = std::vector<double>(window.num_frames, 0.0),
  };
  if (layout.total_mass <= 0.0) {
    return com;
  }

  const double inv_total_mass = 1.0 / layout.total_mass;
  constexpr size_t K_FRAME_GRAIN_SIZE = 64;
  tbb::parallel_for(tbb::blocked_range<size_t>(0, window.num_frames, K_FRAME_GRAIN_SIZE),
                    [&](const tbb::blocked_range<size_t> &range) {
                      for (size_t frame_idx = range.begin(); frame_idx != range.end();
                           ++frame_idx) {
                        const auto &frame = frames[window.start_frame + frame_idx];
                        double mom_x = 0.0;
                        double mom_y = 0.0;
                        double mom_z = 0.0;
                        for (size_t atom_idx = 0; atom_idx < window.num_atoms; ++atom_idx) {
                          const double mass = layout.masses[layout.atom_elem_idx[atom_idx]];
                          const auto vel = frame.atomVelocity(atom_idx);
                          mom_x += static_cast<double>(vel.x()) * mass;
                          mom_y += static_cast<double>(vel.y()) * mass;
                          mom_z += static_cast<double>(vel.z()) * mass;
                        }
                        com.x[frame_idx] = mom_x * inv_total_mass;
                        com.y[frame_idx] = mom_y * inv_total_mass;
                        com.z[frame_idx] = mom_z * inv_total_mass;
                      }
                    });

  return com;
}

[[nodiscard]] PartialVACFResult
assemblePartialVACFResult(const std::vector<std::vector<double>> &elem_sums,
                          const ElementMassLayout &layout, size_t num_frames, size_t num_atoms) {
  const size_t num_elems = layout.symbols.size();
  const size_t lag_len = elem_sums.empty() ? 0 : elem_sums[0].size();
  PartialVACFResult result;
  std::vector<double> total_unweighted_d(lag_len, 0.0);
  std::vector<double> total_mass_weighted_d(lag_len, 0.0);

  for (size_t elem_idx = 0; elem_idx < num_elems; ++elem_idx) {
    std::vector<real_t> elem_vacf(lag_len, static_cast<real_t>(0.0));
    const auto count_e = static_cast<double>(layout.counts[elem_idx]);
    const double weight_e =
        layout.total_mass > 0.0 ? (count_e * layout.masses[elem_idx]) / layout.total_mass : 0.0;
    result.element_mass_weights[layout.symbols[elem_idx]] = static_cast<real_t>(weight_e);

    for (size_t lag = 0; lag < lag_len; ++lag) {
      const auto n_origins = static_cast<double>(num_frames - lag);
      const double val = elem_sums[elem_idx][lag] / (n_origins * count_e);
      elem_vacf[lag] = static_cast<real_t>(val);
      total_unweighted_d[lag] +=
          elem_sums[elem_idx][lag] / (n_origins * static_cast<double>(num_atoms));
      total_mass_weighted_d[lag] += weight_e * val;
    }
    result.element_vacfs[layout.symbols[elem_idx]] = std::move(elem_vacf);
  }

  result.total_unweighted.resize(lag_len);
  result.total_mass_weighted.resize(lag_len);
  for (size_t lag = 0; lag < lag_len; ++lag) {
    result.total_unweighted[lag] = static_cast<real_t>(total_unweighted_d[lag]);
    result.total_mass_weighted[lag] = static_cast<real_t>(total_mass_weighted_d[lag]);
  }
  return result;
}

[[nodiscard]] PartialMSDResult
assemblePartialMSDResult(const std::vector<std::vector<double>> &elem_sums,
                         const ElementMassLayout &layout, size_t num_frames, size_t num_atoms) {
  const size_t num_elems = layout.symbols.size();
  const size_t lag_len = elem_sums.empty() ? 0 : elem_sums[0].size();
  PartialMSDResult result;
  std::vector<double> total_d(lag_len, 0.0);

  for (size_t elem_idx = 0; elem_idx < num_elems; ++elem_idx) {
    std::vector<real_t> elem_msd(lag_len, static_cast<real_t>(0.0));
    const auto count_e = static_cast<double>(layout.counts[elem_idx]);
    for (size_t lag = 1; lag < lag_len; ++lag) {
      const auto n_origins = static_cast<double>(num_frames - lag);
      const double val = std::max(0.0, elem_sums[elem_idx][lag] / (n_origins * count_e));
      elem_msd[lag] = static_cast<real_t>(val);
      total_d[lag] += elem_sums[elem_idx][lag] / (n_origins * static_cast<double>(num_atoms));
    }
    result.element_msds[layout.symbols[elem_idx]] = std::move(elem_msd);
  }

  result.total.assign(lag_len, static_cast<real_t>(0.0));
  for (size_t lag = 1; lag < lag_len; ++lag) {
    result.total[lag] = static_cast<real_t>(std::max(0.0, total_d[lag]));
  }
  return result;
}

struct alignas(64) MSDThreadScratch {
  std::vector<double> pos_x;
  std::vector<double> pos_y;
  std::vector<double> pos_z;
  std::vector<std::complex<double>> fft_ws;
  std::vector<double> r_sq;
  std::vector<double> s2_sum;
};

struct MsdStreamContext {
  const std::vector<correlation::core::Cell> *frames;
  const ComTrack *com_drift;
  const std::vector<uint8_t> *frame_use_pbc;
  size_t start_frame;
  size_t num_frames;
  size_t lag_len;
};

void accumulateAtomMsd(const MsdStreamContext &ctx, size_t atom_idx, MSDThreadScratch &scratch,
                       std::vector<double> &local_elem) {
  const auto &frames = *ctx.frames;
  const auto &com_drift = *ctx.com_drift;
  const auto &frame_use_pbc = *ctx.frame_use_pbc;

  scratch.pos_x.assign(ctx.num_frames, 0.0);
  scratch.pos_y.assign(ctx.num_frames, 0.0);
  scratch.pos_z.assign(ctx.num_frames, 0.0);

  double unwrapped_x = 0.0;
  double unwrapped_y = 0.0;
  double unwrapped_z = 0.0;
  double mean_x = 0.0;
  double mean_y = 0.0;
  double mean_z = 0.0;

  for (size_t frame_idx = 1; frame_idx < ctx.num_frames; ++frame_idx) {
    const size_t traj_frame = ctx.start_frame + frame_idx;
    const auto &curr_frame = frames[traj_frame];
    const auto raw_delta = curr_frame.atoms()[atom_idx].position() -
                           frames[traj_frame - 1].atoms()[atom_idx].position();
    const auto min_delta =
        (frame_use_pbc[frame_idx] != 0U) ? curr_frame.minimumImage(raw_delta) : raw_delta;
    unwrapped_x += static_cast<double>(min_delta.x());
    unwrapped_y += static_cast<double>(min_delta.y());
    unwrapped_z += static_cast<double>(min_delta.z());
    const double rel_x = unwrapped_x - com_drift.x[frame_idx];
    const double rel_y = unwrapped_y - com_drift.y[frame_idx];
    const double rel_z = unwrapped_z - com_drift.z[frame_idx];
    scratch.pos_x[frame_idx] = rel_x;
    scratch.pos_y[frame_idx] = rel_y;
    scratch.pos_z[frame_idx] = rel_z;
    mean_x += rel_x;
    mean_y += rel_y;
    mean_z += rel_z;
  }

  const double inv_frames = 1.0 / static_cast<double>(ctx.num_frames);
  mean_x *= inv_frames;
  mean_y *= inv_frames;
  mean_z *= inv_frames;

  scratch.r_sq.resize(ctx.num_frames);
  double sum_r_sq = 0.0;
  for (size_t frame_idx = 0; frame_idx < ctx.num_frames; ++frame_idx) {
    scratch.pos_x[frame_idx] -= mean_x;
    scratch.pos_y[frame_idx] -= mean_y;
    scratch.pos_z[frame_idx] -= mean_z;
    const double pos_x_val = scratch.pos_x[frame_idx];
    const double pos_y_val = scratch.pos_y[frame_idx];
    const double pos_z_val = scratch.pos_z[frame_idx];
    const double r2_val =
        (pos_x_val * pos_x_val) + (pos_y_val * pos_y_val) + (pos_z_val * pos_z_val);
    scratch.r_sq[frame_idx] = r2_val;
    sum_r_sq += r2_val;
  }

  scratch.s2_sum.assign(ctx.lag_len, 0.0);
  const std::span<double> s2_span(scratch.s2_sum.data(), ctx.lag_len);
  autocorrelateAccumulate(scratch.pos_x, scratch.fft_ws, s2_span);
  autocorrelateAccumulate(scratch.pos_y, scratch.fft_ws, s2_span);
  autocorrelateAccumulate(scratch.pos_z, scratch.fft_ws, s2_span);

  double s1_running = 2.0 * sum_r_sq;
  for (size_t lag = 1; lag < ctx.lag_len; ++lag) {
    s1_running -= scratch.r_sq[lag - 1] + scratch.r_sq[ctx.num_frames - lag];
    local_elem[lag] += std::max(0.0, s1_running - (2.0 * scratch.s2_sum[lag]));
  }
}

} // namespace

PartialVACFResult DynamicsAnalyzer::calculatePartialVACF(const correlation::core::Trajectory &traj,
                                                         MaxFrames max_correlation_frames_arg,
                                                         StartFrame start_frame_arg,
                                                         EndFrame end_frame_arg) {
  int max_correlation_frames = max_correlation_frames_arg.value;
  if (traj.getFrameCount() < 2) {
    return {};
  }
  const auto &frames = traj.getFrames();
  const size_t total_frames = frames.size();
  if (total_frames < 2) {
    return {};
  }

  const size_t start_frame = std::min(start_frame_arg.value, total_frames - 1);
  const size_t end_frame = std::min(end_frame_arg.value, total_frames);
  if (start_frame >= end_frame || (end_frame - start_frame) < 2) {
    return {};
  }

  const size_t num_frames = end_frame - start_frame;
  const size_t num_atoms = frames[start_frame].atoms().size();
  if (num_atoms == 0) {
    return {};
  }
  for (size_t frame_idx = start_frame + 1; frame_idx < end_frame; ++frame_idx) {
    if (frames[frame_idx].atoms().size() != num_atoms) {
      throw std::invalid_argument(
          "DynamicsAnalyzer requires a constant atom count across analyzed frames (frame " +
          std::to_string(start_frame) + " has " + std::to_string(num_atoms) + " atoms, frame " +
          std::to_string(frame_idx) + " has " + std::to_string(frames[frame_idx].atoms().size()) +
          " atoms).");
    }
  }
  if (max_correlation_frames < 0) {
    max_correlation_frames = std::max(1, static_cast<int>(num_frames / 2));
  } else if (std::cmp_greater_equal(max_correlation_frames, num_frames)) {
    max_correlation_frames = static_cast<int>(num_frames) - 1;
  }
  if (max_correlation_frames <= 0) {
    return {};
  }

  const ElementMassLayout layout = buildElementMassLayout(frames[start_frame].atoms());
  if (layout.total_mass <= 0.0) {
    return {};
  }
  const ComTrack com_vel = computeComVelocityTrack(
      frames,
      FrameWindow{.start_frame = start_frame, .num_frames = num_frames, .num_atoms = num_atoms},
      layout);

  const size_t num_elems = layout.symbols.size();
  const size_t lag_len = static_cast<size_t>(max_correlation_frames) + 1;

  struct alignas(64) VacfThreadScratch {
    std::vector<double> vel_x;
    std::vector<double> vel_y;
    std::vector<double> vel_z;
    std::vector<std::complex<double>> workspace;
  };

  tbb::enumerable_thread_specific<std::vector<std::vector<double>>> ets_elem_vacf([&] {
    return std::vector<std::vector<double>>(num_elems, std::vector<double>(lag_len, 0.0));
  });
  tbb::enumerable_thread_specific<VacfThreadScratch> ets_ws([num_frames] {
    return VacfThreadScratch{
        .vel_x = std::vector<double>(num_frames, 0.0),
        .vel_y = std::vector<double>(num_frames, 0.0),
        .vel_z = std::vector<double>(num_frames, 0.0),
        .workspace = {},
    };
  });

  // Stream atoms in cache-resident thread-local tracks: O(N_threads * T) RAM instead of O(N * T).
  tbb::parallel_for(static_cast<size_t>(0), num_atoms, [&](size_t atom_idx) {
    auto &local_elem = ets_elem_vacf.local()[layout.atom_elem_idx[atom_idx]];
    auto &scratch = ets_ws.local();
    for (size_t frame_idx = 0; frame_idx < num_frames; ++frame_idx) {
      const auto vel = frames[start_frame + frame_idx].atomVelocity(atom_idx);
      scratch.vel_x[frame_idx] = static_cast<double>(vel.x()) - com_vel.x[frame_idx];
      scratch.vel_y[frame_idx] = static_cast<double>(vel.y()) - com_vel.y[frame_idx];
      scratch.vel_z[frame_idx] = static_cast<double>(vel.z()) - com_vel.z[frame_idx];
    }
    const std::span<double> accum_span(local_elem.data(), lag_len);
    autocorrelateAccumulate(scratch.vel_x, scratch.workspace, accum_span);
    autocorrelateAccumulate(scratch.vel_y, scratch.workspace, accum_span);
    autocorrelateAccumulate(scratch.vel_z, scratch.workspace, accum_span);
  });

  std::vector<std::vector<double>> elem_sums(num_elems, std::vector<double>(lag_len, 0.0));
  for (const auto &local_all : ets_elem_vacf) {
    for (size_t elem_idx = 0; elem_idx < num_elems; ++elem_idx) {
      for (size_t lag = 0; lag < lag_len; ++lag) {
        elem_sums[elem_idx][lag] += local_all[elem_idx][lag];
      }
    }
  }

  return assemblePartialVACFResult(elem_sums, layout, num_frames, num_atoms);
}

std::vector<real_t> DynamicsAnalyzer::calculateVACF(const correlation::core::Trajectory &traj,
                                                    MaxFrames max_correlation_frames_arg,
                                                    StartFrame start_frame_arg,
                                                    EndFrame end_frame_arg) {
  return calculatePartialVACF(traj, max_correlation_frames_arg, start_frame_arg, end_frame_arg)
      .total_unweighted;
}

PartialMSDResult DynamicsAnalyzer::calculatePartialMSD(const correlation::core::Trajectory &traj,
                                                       MaxFrames max_correlation_frames_arg,
                                                       StartFrame start_frame_arg,
                                                       EndFrame end_frame_arg,
                                                       bool remove_com_drift) {
  int max_correlation_frames = max_correlation_frames_arg.value;
  if (traj.getFrameCount() < 2) {
    return {};
  }
  const auto &frames = traj.getFrames();
  const size_t total_frames = frames.size();
  if (total_frames < 2) {
    return {};
  }

  const size_t start_frame = std::min(start_frame_arg.value, total_frames - 1);
  const size_t end_frame = std::min(end_frame_arg.value, total_frames);
  if (start_frame >= end_frame || (end_frame - start_frame) < 2) {
    return {};
  }

  const size_t num_atoms = frames[start_frame].atoms().size();
  if (num_atoms == 0) {
    return {};
  }
  for (size_t frame_idx = start_frame + 1; frame_idx < end_frame; ++frame_idx) {
    if (frames[frame_idx].atoms().size() != num_atoms) {
      throw std::invalid_argument(
          "DynamicsAnalyzer requires a constant atom count across analyzed frames (frame " +
          std::to_string(start_frame) + " has " + std::to_string(num_atoms) + " atoms, frame " +
          std::to_string(frame_idx) + " has " + std::to_string(frames[frame_idx].atoms().size()) +
          " atoms).");
    }
  }

  const size_t num_frames = end_frame - start_frame;
  if (max_correlation_frames < 0 || std::cmp_greater_equal(max_correlation_frames, num_frames)) {
    max_correlation_frames = static_cast<int>(num_frames / 2);
  }
  if (max_correlation_frames <= 0) {
    return {};
  }

  const ElementMassLayout layout = buildElementMassLayout(frames[start_frame].atoms());
  const ComTrack com_drift = remove_com_drift
                                 ? computeComDriftTrack(frames,
                                                        FrameWindow{.start_frame = start_frame,
                                                                    .num_frames = num_frames,
                                                                    .num_atoms = num_atoms},
                                                        layout)
                                 : ComTrack{
                                       .x = std::vector<double>(num_frames, 0.0),
                                       .y = std::vector<double>(num_frames, 0.0),
                                       .z = std::vector<double>(num_frames, 0.0),
                                   };

  std::vector<uint8_t> frame_use_pbc(num_frames, 0U);
  for (size_t frame_idx = 1; frame_idx < num_frames; ++frame_idx) {
    frame_use_pbc[frame_idx] =
        (frames[start_frame + frame_idx].volume() > static_cast<real_t>(1e-9)) ? 1U : 0U;
  }

  const size_t num_elems = layout.symbols.size();
  const size_t lag_len = static_cast<size_t>(max_correlation_frames) + 1;

  tbb::enumerable_thread_specific<std::vector<std::vector<double>>> ets_elem_msd([&] {
    return std::vector<std::vector<double>>(num_elems, std::vector<double>(lag_len, 0.0));
  });
  tbb::enumerable_thread_specific<MSDThreadScratch> ets_scratch;

  const MsdStreamContext stream_ctx{
      .frames = &frames,
      .com_drift = &com_drift,
      .frame_use_pbc = &frame_use_pbc,
      .start_frame = start_frame,
      .num_frames = num_frames,
      .lag_len = lag_len,
  };

  // Stream atoms in cache-resident thread-local tracks: O(N_threads * T) RAM instead of O(N * T).
  tbb::parallel_for(static_cast<size_t>(0), num_atoms, [&](size_t atom_idx) {
    auto &local_elem = ets_elem_msd.local()[layout.atom_elem_idx[atom_idx]];
    accumulateAtomMsd(stream_ctx, atom_idx, ets_scratch.local(), local_elem);
  });

  std::vector<std::vector<double>> elem_sums(num_elems, std::vector<double>(lag_len, 0.0));
  for (const auto &local_all : ets_elem_msd) {
    for (size_t elem_idx = 0; elem_idx < num_elems; ++elem_idx) {
      for (size_t lag = 1; lag < lag_len; ++lag) {
        elem_sums[elem_idx][lag] += local_all[elem_idx][lag];
      }
    }
  }

  return assemblePartialMSDResult(elem_sums, layout, num_frames, num_atoms);
}

std::vector<real_t> DynamicsAnalyzer::calculateMSD(const correlation::core::Trajectory &traj,
                                                   MaxFrames max_correlation_frames_arg,
                                                   StartFrame start_frame_arg,
                                                   EndFrame end_frame_arg, bool remove_com_drift) {
  return calculatePartialMSD(traj, max_correlation_frames_arg, start_frame_arg, end_frame_arg,
                             remove_com_drift)
      .total;
}

std::vector<real_t>
DynamicsAnalyzer::calculateNormalizedVACF(const correlation::core::Trajectory &traj,
                                          MaxFrames max_correlation_frames, StartFrame start_frame,
                                          EndFrame end_frame) {
  std::vector<real_t> vacf = calculateVACF(traj, max_correlation_frames, start_frame, end_frame);
  if (!vacf.empty() && vacf[0] != static_cast<real_t>(0.0)) {
    const double inv_c0 = 1.0 / static_cast<double>(vacf[0]);
    for (real_t &val : vacf) {
      val = static_cast<real_t>(static_cast<double>(val) * inv_c0);
    }
  }
  return vacf;
}

std::pair<std::vector<real_t>, std::vector<real_t>>
DynamicsAnalyzer::calculateVDOS(const std::vector<real_t> &vacf, real_t time_step,
                                VDOSWindowType window_type, size_t zero_pad_factor) {
  if (vacf.empty() || time_step <= static_cast<real_t>(0.0) || !std::isfinite(time_step)) {
    return {};
  }

  const size_t num_frames = vacf.size();
  const size_t fft_len = computeEvenPaddedFFTSize(num_frames, zero_pad_factor);
  const size_t num_freq_points = fft_len / 2 + 1;

  // Build exact even-symmetric zero-padded sequence in double precision for numerical stability.
  // Re(DFT[j]) = x_0 + 2 * sum_{k=1}^{M-1} x_k * cos(2*pi*j*k / L), giving the exact trapezoidal
  // cosine transform with 1/2 endpoint weight at t = 0 and zero imaginary component.
  std::vector<std::complex<double>> buffer(fft_len, {0.0, 0.0});
  buffer[0] = {static_cast<double>(vacf[0]) * evaluateVdosWindow(0, num_frames, window_type), 0.0};

  const size_t half_len = fft_len / 2;
  for (size_t k = 1; k < num_frames; ++k) {
    const double val =
        static_cast<double>(vacf[k]) * evaluateVdosWindow(k, num_frames, window_type);
    buffer[k] = {val, 0.0};
    if (k < half_len) {
      buffer[fft_len - k] = {val, 0.0};
    }
  }

  correlation::math::computeFFT(buffer, false);

  std::vector<real_t> frequencies(num_freq_points);
  std::vector<real_t> intensities(num_freq_points);

  // dt in fs -> 1000.0 / (L * dt) is d_nu in THz.
  const auto dt_d = static_cast<double>(time_step);
  const double d_nu = 1000.0 / (static_cast<double>(fft_len) * dt_d);

  for (size_t j = 0; j < num_freq_points; ++j) {
    frequencies[j] = static_cast<real_t>(static_cast<double>(j) * d_nu);
    // Clamp tiny negative numerical ripples from finite-time truncation to 0.
    const double raw_val = buffer[j].real() * dt_d;
    intensities[j] = static_cast<real_t>(std::isfinite(raw_val) ? std::max(0.0, raw_val) : 0.0);
  }

  return {std::move(frequencies), std::move(intensities)};
}

real_t DynamicsAnalyzer::computeDiffusionCoefficientMSD(const std::vector<real_t> &time,
                                                        const std::vector<real_t> &msd) {
  if (time.size() < 2 || time.size() != msd.size()) {
    return static_cast<real_t>(0.0);
  }
  // Centered OLS in double precision on the second half to prevent catastrophic cancellation.
  const size_t start_idx = time.size() / 2;
  const size_t num_points = time.size() - start_idx;
  if (num_points < 2) {
    return static_cast<real_t>(0.0);
  }

  double mean_x = 0.0;
  double mean_y = 0.0;
  for (size_t idx = start_idx; idx < time.size(); ++idx) {
    mean_x += static_cast<double>(time[idx]);
    mean_y += static_cast<double>(msd[idx]);
  }
  const auto inv_n = 1.0 / static_cast<double>(num_points);
  mean_x *= inv_n;
  mean_y *= inv_n;

  double var_x = 0.0;
  double cov_xy = 0.0;
  for (size_t idx = start_idx; idx < time.size(); ++idx) {
    const double diff_x = static_cast<double>(time[idx]) - mean_x;
    const double diff_y = static_cast<double>(msd[idx]) - mean_y;
    var_x += diff_x * diff_x;
    cov_xy += diff_x * diff_y;
  }

  if (var_x < 1e-18 || !std::isfinite(var_x) || !std::isfinite(cov_xy)) {
    return static_cast<real_t>(0.0);
  }

  const double slope = cov_xy / var_x;
  if (slope < 0.0 || !std::isfinite(slope)) {
    return static_cast<real_t>(0.0); // Self-diffusion coefficient cannot be negative
  }
  // D = slope / 6.0
  return static_cast<real_t>(slope / 6.0);
}

real_t DynamicsAnalyzer::computeDiffusionCoefficientVACF(const std::vector<real_t> &time,
                                                         const std::vector<real_t> &vacf) {
  if (time.size() < 2 || time.size() != vacf.size()) {
    return static_cast<real_t>(0.0);
  }
  double integral = 0.0;
  for (size_t time_idx = 0; time_idx < time.size() - 1; ++time_idx) {
    const double dt_step =
        static_cast<double>(time[time_idx + 1]) - static_cast<double>(time[time_idx]);
    if (dt_step <= 0.0 || !std::isfinite(dt_step)) {
      return static_cast<real_t>(0.0); // Time must be strictly increasing
    }
    integral += 0.5 *
                (static_cast<double>(vacf[time_idx]) + static_cast<double>(vacf[time_idx + 1])) *
                dt_step;
  }
  if (integral < 0.0 || !std::isfinite(integral)) {
    return static_cast<real_t>(0.0); // Self-diffusion coefficient cannot be negative
  }
  // Green-Kubo: D = 1/3 * integral
  return static_cast<real_t>(integral / 3.0);
}

real_t DynamicsAnalyzer::computeRelaxationTime(const std::vector<real_t> &time,
                                               const std::vector<real_t> &normalized_vacf) {
  if (time.size() < 2 || time.size() != normalized_vacf.size()) {
    return static_cast<real_t>(0.0);
  }
  double integral = 0.0;
  for (size_t time_idx = 0; time_idx < time.size() - 1; ++time_idx) {
    const double dt_step =
        static_cast<double>(time[time_idx + 1]) - static_cast<double>(time[time_idx]);
    if (dt_step <= 0.0 || !std::isfinite(dt_step)) {
      return static_cast<real_t>(0.0); // Time must be strictly increasing
    }
    integral += 0.5 *
                (static_cast<double>(normalized_vacf[time_idx]) +
                 static_cast<double>(normalized_vacf[time_idx + 1])) *
                dt_step;
  }
  if (integral < 0.0 || !std::isfinite(integral)) {
    return static_cast<real_t>(0.0); // Relaxation time must be non-negative
  }
  return static_cast<real_t>(integral);
}

} // namespace correlation::analysis
