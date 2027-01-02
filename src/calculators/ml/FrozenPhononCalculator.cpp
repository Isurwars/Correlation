/**
 * @file FrozenPhononCalculator.cpp
 * @brief Implementation of FrozenPhononCalculator for harmonic lattice dynamics.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/ml/FrozenPhononCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/ml/EliashbergCalculator.hpp"
#include "calculators/scattering/LDOSPostProcessor.hpp"
#include "math/Eigensolver.hpp"
#include "mlip/MLIPModelFactory.hpp"
#include "mlip/OrbV3GNNModel.hpp"
#include "mlip/TorchGNNModel.hpp"
#include "physics/PhysicalData.hpp"

#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace correlation::calculators {

namespace {

const bool REGISTERED =
    CalculatorFactory::registerTypeSafe<FrozenPhononCalculator>("FrozenPhononCalculator");

// Exact CODATA conversion: sqrt(eV / (Angstrom^2 * Da)) / (2 * pi * 1e12) [THz]
constexpr double K_EV_ANG2_AMU_TO_THZ = 15.633302300230191;
constexpr double K_THZ_TO_MEV = 4.135667696923859;
constexpr double K_KB_EV_PER_K = 8.617333262e-5;
constexpr double K_HBAR2_OVER_2AMU_EV_A2 = 2.09008e-3;
constexpr double K_TWO_PI = 2.0 * std::numbers::pi;
constexpr double K_WS_TIE_TOL_SQ = 1e-8;

struct DisplacementCapture {
  std::vector<double> force_constants;
  std::vector<double> fermi_dos_gradients;
  std::vector<double> atom_fermi_dos;
  bool has_ldos{false};
};

[[nodiscard]] std::vector<double> collectAtomicMasses(const correlation::core::Cell &cell);
void accumulateSpeciesModeWeights(const PhononModeSet &modes, size_t mode_idx,
                                  const std::vector<std::string> &atom_symbols,
                                  std::map<std::string, double> &weights_out);

[[nodiscard]] std::vector<real_t> buildLdosEnergyGrid(const mlip::MLIPOutput &output) {
  return LDOSPostProcessor::buildEnergyGrid(output.ldos_bins, output.ldos_e_min, output.ldos_e_max);
}

[[nodiscard]] double evaluateAtomFermiDos(const mlip::MLIPOutput &output, size_t atom_idx,
                                          real_t electronic_temp_k) {
  if (output.ldos_bins == 0 || output.ldos.empty()) {
    return 0.0;
  }
  const auto atom_ldos = output.getLdos(atom_idx);
  if (atom_ldos.size() < output.ldos_bins) {
    return 0.0;
  }
  const auto energies = buildLdosEnergyGrid(output);
  return static_cast<double>(LDOSPostProcessor::evaluateFermiDos(
      energies, atom_ldos.subspan(0, energies.size()), electronic_temp_k));
}

[[nodiscard]] double evaluateAtomBandCenter(const mlip::MLIPOutput &output, size_t atom_idx) {
  if (output.ldos_bins == 0 || output.ldos.empty()) {
    return 0.0;
  }
  const auto atom_ldos = output.getLdos(atom_idx);
  if (atom_ldos.size() < output.ldos_bins) {
    return 0.0;
  }
  const auto energies = buildLdosEnergyGrid(output);
  double num = 0.0;
  double den = 0.0;
  for (size_t bin = 0; bin < energies.size(); ++bin) {
    const auto energy = static_cast<double>(energies[bin]);
    if (energy > 0.0) {
      break;
    }
    const double dos = std::max(0.0, static_cast<double>(atom_ldos[bin]));
    num += energy * dos;
    den += dos;
  }
  return (den > 1e-12) ? (num / den) : 0.0;
}

struct SiteGradSpec {
  size_t atom_i{0};
  size_t n_atoms{0};
  double delta{0.02};
};

[[nodiscard]] double computeAllSiteBandCenterGrad(const mlip::MLIPOutput &out_plus,
                                                  const mlip::MLIPOutput &out_minus,
                                                  const SiteGradSpec &spec) {
  const double inv_2d = 0.5 / spec.delta;
  double grad_sq = 0.0;
  double self_grad = 0.0;
  for (size_t site = 0; site < spec.n_atoms; ++site) {
    const double deriv =
        (evaluateAtomBandCenter(out_plus, site) - evaluateAtomBandCenter(out_minus, site)) * inv_2d;
    grad_sq += deriv * deriv;
    if (site == spec.atom_i) {
      self_grad = deriv;
    }
  }
  const double mag = std::sqrt(grad_sq);
  return (self_grad < 0.0) ? -mag : mag;
}

[[nodiscard]] std::string findDefaultForceModelPath() {
  if (!mlip::MLIPModelFactory::hasLibTorch()) {
    return {};
  }
  std::vector<std::filesystem::path> dirs = {"models", "../models", "../../models"};
  if (const char *home_env = std::getenv("HOME"); home_env != nullptr) {
    const std::filesystem::path home_dir(home_env);
    dirs.push_back(home_dir / ".local/share/correlation/models");
    dirs.push_back(home_dir / "Projects/Correlation/models");
  }
  for (const auto &dir : dirs) {
    const auto candidate = dir / "joint_correlation.ts.pt";
    std::error_code err_code;
    if (std::filesystem::is_regular_file(candidate, err_code)) {
      return candidate.string();
    }
  }
  return {};
}

[[nodiscard]] std::unique_ptr<mlip::MLIPInterface> createDefaultForceModel() {
  if (const std::string ts_path = findDefaultForceModelPath(); !ts_path.empty()) {
    const mlip::MLIPModelConfig cfg{
        .backend = mlip::MLIPBackend::TorchGNN,
        .model_path = ts_path,
        .device = "cpu",
        .cutoff = static_cast<real_t>(0.0),
    };
    if (auto created = mlip::MLIPModelFactory::create(cfg); created) {
      return std::move(*created);
    }
  }
  auto orb_model = std::make_unique<mlip::OrbV3GNNModel>();
  if (!orb_model->isLoaded()) {
    throw std::runtime_error(
        "FrozenPhononCalculator: no MLIP model provided and default weights not found.");
  }
  if (!orb_model->hasDirectForces()) {
    throw std::runtime_error(
        "FrozenPhononCalculator: default joint_ldos.bin has no direct forces head; "
        "build with -DCORRELATION_ENABLE_LIBTORCH=ON and provide models/joint_correlation.ts.pt.");
  }
  return orb_model;
}

[[nodiscard]] double computeModeEliashbergWeight(const PhononModeSet &modes, size_t mode_idx,
                                                 std::span<const double> masses,
                                                 std::span<const double> band_grad,
                                                 std::span<const double> atom_fermi) noexcept {
  const size_t n_prim = masses.size();
  const size_t dim = 3 * n_prim;
  if (n_prim == 0 || band_grad.size() != dim || atom_fermi.size() != n_prim) {
    return 0.0;
  }

  const bool has_vecs = modes.eigenvectors.size() >= dim * dim;
  double coupling_sum = 0.0;
  if (has_vecs) {
    const auto *vec = modes.eigenvectors.data() + mode_idx * dim;
    for (size_t atom = 0; atom < n_prim; ++atom) {
      const double n_fermi = atom_fermi[atom];
      if (n_fermi <= 1e-12 || masses[atom] <= 0.0) {
        continue;
      }
      const std::complex<double> proj = vec[3 * atom + 0] * band_grad[3 * atom + 0] +
                                        vec[3 * atom + 1] * band_grad[3 * atom + 1] +
                                        vec[3 * atom + 2] * band_grad[3 * atom + 2];
      // Hopfield mode weight: sum_i (N_i(E_F) / M_i) * |e_i(q,nu) . grad_R E_c(i)|^2 [eV/(amu*A^2)]
      coupling_sum += (n_fermi * std::norm(proj)) / masses[atom];
    }
    return coupling_sum;
  }

  // Fallback: isotropic average when eigenvectors are disabled
  for (size_t atom = 0; atom < n_prim; ++atom) {
    const double n_fermi = atom_fermi[atom];
    if (n_fermi <= 1e-12 || masses[atom] <= 0.0) {
      continue;
    }
    const double grad_sq = band_grad[3 * atom + 0] * band_grad[3 * atom + 0] +
                           band_grad[3 * atom + 1] * band_grad[3 * atom + 1] +
                           band_grad[3 * atom + 2] * band_grad[3 * atom + 2];
    coupling_sum += (n_fermi * grad_sq) / (3.0 * masses[atom] * static_cast<double>(n_prim));
  }
  return coupling_sum;
}

struct EliashbergBroadeningConfig {
  double sigma{0.5};
  double omega_min{0.5};
  double mode_norm{1.0};
};

void accumulateEliashbergGaussians(
    std::span<const PhononModeSet> q_modes, std::span<const double> masses,
    std::span<const double> fermi_grad, std::span<const double> atom_fermi,
    const std::vector<std::string> &atom_symbols, const std::vector<real_t> &bins,
    const EliashbergBroadeningConfig &cfg, std::vector<double> &total_accum,
    std::map<std::string, std::vector<double>> &partial_accum) {
  const double inv_two_sigma_sq = 0.5 / (cfg.sigma * cfg.sigma);
  const double norm_prefactor = 1.0 / (cfg.sigma * std::sqrt(K_TWO_PI));
  const size_t n_bins = bins.size();

  std::map<std::string, double> species_w;
  for (const auto &modes : q_modes) {
    for (size_t mode_idx = 0; mode_idx < modes.frequencies_mev.size(); ++mode_idx) {
      const double freq_mev = modes.frequencies_mev[mode_idx];
      if (freq_mev <= cfg.omega_min) {
        continue;
      }
      const double coupling =
          computeModeEliashbergWeight(modes, mode_idx, masses, fermi_grad, atom_fermi);
      if (coupling <= 0.0) {
        continue;
      }
      // Dimensionless mode coupling: lambda_{q,nu} = 2*(hbar^2/2m_u)*coupling / (hbar*omega_eV)^2
      // Contribution to a2F(w) = (1 / (2 N_q)) * lambda_{q,nu} * w_{q,nu} * G_sigma(w - w_{q,nu})
      const double freq_ev = freq_mev * 1e-3;
      const double lambda_mode = (2.0 * K_HBAR2_OVER_2AMU_EV_A2 * coupling) / (freq_ev * freq_ev);
      const double weight_mev = 0.5 * cfg.mode_norm * lambda_mode * freq_mev;
      accumulateSpeciesModeWeights(modes, mode_idx, atom_symbols, species_w);
      for (size_t bin = 0; bin < n_bins; ++bin) {
        const double diff = static_cast<double>(bins[bin]) - freq_mev;
        if (std::abs(diff) > 5.0 * cfg.sigma) {
          continue;
        }
        const double contrib =
            weight_mev * norm_prefactor * std::exp(-diff * diff * inv_two_sigma_sq);
        total_accum[bin] += contrib;
        for (const auto &[sym, s_weight] : species_w) {
          partial_accum[sym][bin] += contrib * s_weight;
        }
      }
    }
  }
}

[[nodiscard]] correlation::analysis::Histogram buildJointEliashbergHistogram(
    const correlation::core::Cell &prim, std::span<const PhononModeSet> q_modes,
    const correlation::analysis::Histogram &phonon_dos, std::span<const double> fermi_grad,
    std::span<const double> atom_fermi, const FrozenPhononParams &params) {
  correlation::analysis::Histogram hist;
  if (q_modes.empty() || phonon_dos.bins.empty() || prim.atomCount() == 0) {
    return hist;
  }

  const auto masses = collectAtomicMasses(prim);
  const size_t n_bins = phonon_dos.bins.size();
  const EliashbergBroadeningConfig cfg{
      .sigma = std::max(1e-3, static_cast<double>(params.dos_sigma_mev)),
      .omega_min = std::max(1e-3, static_cast<double>(params.omega_min_mev)),
      .mode_norm = 1.0 / (static_cast<double>(q_modes.size()) * static_cast<double>(prim.atomCount())),
  };

  std::vector<std::string> atom_symbols;
  atom_symbols.reserve(prim.atomCount());
  std::map<std::string, std::vector<double>> partial_accum;
  for (const auto &atom : prim.atoms()) {
    atom_symbols.push_back(atom.element().symbol);
    partial_accum.try_emplace(atom.element().symbol, n_bins, 0.0);
  }
  std::vector<double> total_accum(n_bins, 0.0);

  accumulateEliashbergGaussians(q_modes, masses, fermi_grad, atom_fermi, atom_symbols,
                                phonon_dos.bins, cfg, total_accum, partial_accum);

  hist.bins = phonon_dos.bins;
  auto &total_out = hist.partials["Total"];
  total_out.resize(n_bins);
  for (size_t bin = 0; bin < n_bins; ++bin) {
    total_out[bin] = static_cast<real_t>(std::max(0.0, total_accum[bin]));
  }
  for (const auto &[sym, vals] : partial_accum) {
    auto &spec_out = hist.partials[sym];
    spec_out.resize(n_bins);
    for (size_t bin = 0; bin < n_bins; ++bin) {
      spec_out[bin] = static_cast<real_t>(std::max(0.0, vals[bin]));
    }
  }

  hist.title = "Frozen-Phonon Eliashberg Spectral Function α²F(ω)";
  hist.x_label = "Phonon Energy ħω";
  hist.y_label = "α²F(ω)";
  hist.x_unit = "meV";
  hist.y_unit = "dimensionless";
  hist.description = "Mode-resolved Eliashberg α²F(ω) computed jointly with harmonic phonon DOS.";
  hist.file_suffix = "_phonon_a2f";
  hist.compute_count = 1;
  return hist;
}

[[nodiscard]] bool isCancelled(const std::atomic<bool> *cancel_flag) noexcept {
  return cancel_flag != nullptr && cancel_flag->load(std::memory_order_relaxed);
}

[[nodiscard]] double eigenvalueToTHz(double lambda) noexcept {
  if (!std::isfinite(lambda)) {
    return 0.0;
  }
  const double mag = std::sqrt(std::abs(lambda)) * K_EV_ANG2_AMU_TO_THZ;
  return (lambda < 0.0) ? -mag : mag;
}

[[nodiscard]] std::vector<double> collectAtomicMasses(const correlation::core::Cell &cell) {
  const auto &atoms = cell.atoms();
  std::vector<double> masses(atoms.size(), 1.0);
  for (size_t idx = 0; idx < atoms.size(); ++idx) {
    const auto mass_opt = correlation::physics::findAtomicMass(atoms[idx].element().symbol);
    if (!mass_opt.has_value() || *mass_opt <= static_cast<real_t>(0.0)) {
      throw std::invalid_argument("FrozenPhononCalculator: unknown or non-positive atomic mass "
                                  "for element '" +
                                  atoms[idx].element().symbol + "'.");
    }
    masses[idx] = static_cast<double>(*mass_opt);
  }
  return masses;
}

[[nodiscard]] std::complex<double>
computeMinImagePhase(const correlation::math::Vector3<double> &diff_cart,
                     const correlation::math::Matrix3<double> &super_lat,
                     const correlation::math::Matrix3<double> &prim_inv_lat,
                     const correlation::math::Vector3<double> &q_frac) noexcept {
  using correlation::math::Vector3;
  std::array<Vector3<double>, 27> candidates{};
  std::array<double, 27> dist_sq{};
  double min_sq = std::numeric_limits<double>::max();

  size_t idx = 0;
  for (int shift_a = -1; shift_a <= 1; ++shift_a) {
    for (int shift_b = -1; shift_b <= 1; ++shift_b) {
      for (int shift_c = -1; shift_c <= 1; ++shift_c) {
        const Vector3<double> shift = super_lat[0] * static_cast<double>(shift_a) +
                                      super_lat[1] * static_cast<double>(shift_b) +
                                      super_lat[2] * static_cast<double>(shift_c);
        const Vector3<double> disp = diff_cart + shift;
        const double dist2 = correlation::math::normSq(disp);
        candidates.at(idx) = disp;
        dist_sq.at(idx) = dist2;
        min_sq = std::min(min_sq, dist2);
        ++idx;
      }
    }
  }

  std::complex<double> phase_sum{0.0, 0.0};
  int multiplicity = 0;
  for (size_t cand = 0; cand < 27; ++cand) {
    if (dist_sq.at(cand) <= min_sq + K_WS_TIE_TOL_SQ) {
      const Vector3<double> disp_frac = prim_inv_lat * candidates.at(cand);
      const double angle = K_TWO_PI * correlation::math::dot(q_frac, disp_frac);
      phase_sum += std::complex<double>(std::cos(angle), std::sin(angle));
      ++multiplicity;
    }
  }
  return (multiplicity > 0) ? (phase_sum / static_cast<double>(multiplicity))
                            : std::complex<double>{1.0, 0.0};
}

[[nodiscard]] std::vector<double>
computeParticipationRatios(const std::vector<std::complex<double>> &eigenvectors, size_t n_prim) {
  const size_t dim = 3 * n_prim;
  std::vector<double> ratios(dim, 0.0);
  if (eigenvectors.size() < dim * dim || n_prim == 0) {
    return ratios;
  }

  for (size_t mode = 0; mode < dim; ++mode) {
    const auto *vec = eigenvectors.data() + mode * dim;
    double ipr = 0.0;
    for (size_t atom = 0; atom < n_prim; ++atom) {
      const double weight_atom = std::norm(vec[3 * atom + 0]) + std::norm(vec[3 * atom + 1]) +
                                 std::norm(vec[3 * atom + 2]);
      ipr += weight_atom * weight_atom;
    }
    ratios[mode] = (ipr > 0.0) ? (1.0 / (static_cast<double>(n_prim) * ipr)) : 0.0;
  }
  return ratios;
}

[[nodiscard]] std::vector<correlation::math::Vector3<double>>
buildQMesh(const std::array<int, 3> &q_mesh) {
  const int nqx = std::max(1, q_mesh[0]);
  const int nqy = std::max(1, q_mesh[1]);
  const int nqz = std::max(1, q_mesh[2]);

  std::vector<correlation::math::Vector3<double>> q_points;
  q_points.reserve(static_cast<size_t>(nqx) * static_cast<size_t>(nqy) * static_cast<size_t>(nqz));

  for (int ix = 0; ix < nqx; ++ix) {
    const double frac_x = static_cast<double>(ix) / static_cast<double>(nqx);
    for (int iy = 0; iy < nqy; ++iy) {
      const double frac_y = static_cast<double>(iy) / static_cast<double>(nqy);
      for (int iz = 0; iz < nqz; ++iz) {
        const double frac_z = static_cast<double>(iz) / static_cast<double>(nqz);
        q_points.emplace_back(frac_x, frac_y, frac_z);
      }
    }
  }
  return q_points;
}

[[nodiscard]] PhononDispersion computeBandDispersion(const correlation::core::Cell &prim,
                                                     const SupercellMapping &mapping,
                                                     std::span<const double> force_constants,
                                                     std::span<const QPointPathSegment> segments,
                                                     const std::atomic<bool> *cancel_flag) {
  PhononDispersion disp;
  if (segments.empty()) {
    return disp;
  }

  const correlation::math::Matrix3<double> prim_inv(prim.inverseLatticeVectors());
  const correlation::math::Matrix3<double> recip_basis =
      correlation::math::transpose(prim_inv) * K_TWO_PI;

  double cumulative_dist = 0.0;
  for (size_t seg_idx = 0; seg_idx < segments.size(); ++seg_idx) {
    const auto &seg = segments[seg_idx];
    const size_t n_pts = std::max<size_t>(2, seg.num_points);
    const size_t start_i =
        (seg_idx > 0 && !disp.q_points.empty() && disp.q_points.back() == seg.start) ? 1 : 0;

    if (start_i == 0) {
      disp.high_sym_ticks.emplace_back(disp.q_points.size(), seg.start_label);
    }

    for (size_t idx = start_i; idx < n_pts; ++idx) {
      const double frac = static_cast<double>(idx) / static_cast<double>(n_pts - 1);
      const correlation::math::Vector3<double> q_pt = seg.start + (seg.end - seg.start) * frac;
      if (!disp.q_points.empty() && idx > 0) {
        const auto dq_cart = recip_basis * (q_pt - disp.q_points.back());
        cumulative_dist += correlation::math::norm(dq_cart);
      }
      disp.q_points.push_back(q_pt);
      disp.q_distances.push_back(cumulative_dist);
    }
    disp.high_sym_ticks.emplace_back(disp.q_points.size() - 1, seg.end_label);
  }

  const size_t total_q = disp.q_points.size();
  disp.bands_thz.resize(total_q);
  disp.bands_mev.resize(total_q);

  const auto eval_q = [&](size_t q_idx) {
    if (isCancelled(cancel_flag)) {
      return;
    }
    auto modes = FrozenPhononCalculator::solveAtQPoint(prim, mapping, force_constants,
                                                       disp.q_points[q_idx], false);
    disp.bands_thz[q_idx] = std::move(modes.frequencies_thz);
    disp.bands_mev[q_idx] = std::move(modes.frequencies_mev);
  };

  if (total_q >= 8) {
    tbb::parallel_for(size_t{0}, total_q, eval_q);
  } else {
    for (size_t q_idx = 0; q_idx < total_q; ++q_idx) {
      eval_q(q_idx);
    }
  }
  return disp;
}

void accumulateSpeciesModeWeights(const PhononModeSet &modes, size_t mode_idx,
                                  const std::vector<std::string> &atom_symbols,
                                  std::map<std::string, double> &weights_out) {
  weights_out.clear();
  const size_t n_prim = atom_symbols.size();
  const size_t dim = 3 * n_prim;

  if (modes.eigenvectors.size() < dim * dim) {
    const double uniform = 1.0 / static_cast<double>(n_prim);
    for (const auto &sym : atom_symbols) {
      weights_out[sym] += uniform;
    }
    return;
  }

  const auto *vec = modes.eigenvectors.data() + mode_idx * dim;
  for (size_t atom = 0; atom < n_prim; ++atom) {
    const double weight =
        std::norm(vec[3 * atom + 0]) + std::norm(vec[3 * atom + 1]) + std::norm(vec[3 * atom + 2]);
    weights_out[atom_symbols[atom]] += weight;
  }
}

void accumulateDosGaussians(std::span<const PhononModeSet> q_modes,
                            const std::vector<std::string> &atom_symbols,
                            const std::vector<real_t> &bins, double sigma, double mode_weight,
                            std::vector<double> &total_accum,
                            std::map<std::string, std::vector<double>> &partial_accum) {
  const double inv_two_sigma_sq = 0.5 / (sigma * sigma);
  const double norm_prefactor = 1.0 / (sigma * std::sqrt(K_TWO_PI));
  const size_t n_bins = bins.size();

  std::map<std::string, double> species_w;
  for (const auto &modes : q_modes) {
    for (size_t mode_idx = 0; mode_idx < modes.frequencies_mev.size(); ++mode_idx) {
      const double freq = modes.frequencies_mev[mode_idx];
      accumulateSpeciesModeWeights(modes, mode_idx, atom_symbols, species_w);
      for (size_t bin = 0; bin < n_bins; ++bin) {
        const double diff = static_cast<double>(bins[bin]) - freq;
        if (std::abs(diff) > 5.0 * sigma) {
          continue;
        }
        const double g_val =
            mode_weight * norm_prefactor * std::exp(-diff * diff * inv_two_sigma_sq);
        total_accum[bin] += g_val;
        for (const auto &[sym, weight] : species_w) {
          partial_accum[sym][bin] += g_val * weight;
        }
      }
    }
  }
}

[[nodiscard]] correlation::analysis::Histogram
buildPhononDosHistogram(const correlation::core::Cell &prim, std::span<const PhononModeSet> q_modes,
                        const FrozenPhononParams &params) {
  correlation::analysis::Histogram hist;
  if (q_modes.empty() || prim.atomCount() == 0) {
    return hist;
  }

  const double sigma = std::max(1e-3, static_cast<double>(params.dos_sigma_mev));
  const size_t n_bins = std::max<size_t>(16, params.dos_num_bins);

  double min_mev = 0.0;
  double max_mev = 0.0;
  for (const auto &modes : q_modes) {
    for (const double freq : modes.frequencies_mev) {
      min_mev = std::min(min_mev, freq);
      max_mev = std::max(max_mev, freq);
    }
  }

  auto e_min = static_cast<double>(params.dos_e_min_mev);
  if (params.dos_e_min_mev >= static_cast<real_t>(0.0) && min_mev < -sigma) {
    e_min = min_mev - 3.0 * sigma;
  }
  const double e_max = (params.dos_e_max_mev > static_cast<real_t>(0.0))
                           ? static_cast<double>(params.dos_e_max_mev)
                           : std::max(e_min + 1.0, max_mev * 1.1 + 3.0 * sigma);
  const double bin_width = (e_max - e_min) / static_cast<double>(n_bins);

  hist.bins.resize(n_bins);
  for (size_t bin = 0; bin < n_bins; ++bin) {
    hist.bins[bin] = static_cast<real_t>(e_min + (static_cast<double>(bin) + 0.5) * bin_width);
  }

  std::vector<std::string> atom_symbols;
  atom_symbols.reserve(prim.atomCount());
  std::map<std::string, std::vector<double>> partial_accum;
  for (const auto &atom : prim.atoms()) {
    atom_symbols.push_back(atom.element().symbol);
    partial_accum.try_emplace(atom.element().symbol, n_bins, 0.0);
  }

  std::vector<double> total_accum(n_bins, 0.0);
  const double mode_weight =
      1.0 / (static_cast<double>(q_modes.size()) * static_cast<double>(3 * prim.atomCount()));
  accumulateDosGaussians(q_modes, atom_symbols, hist.bins, sigma, mode_weight, total_accum,
                         partial_accum);

  double area = 0.0;
  for (const double val : total_accum) {
    area += val * bin_width;
  }
  const double inv_area = (area > 1e-12) ? (1.0 / area) : 1.0;

  auto &total_out = hist.partials["Total"];
  total_out.resize(n_bins);
  for (size_t bin = 0; bin < n_bins; ++bin) {
    total_out[bin] = static_cast<real_t>(total_accum[bin] * inv_area);
  }
  for (const auto &[sym, vals] : partial_accum) {
    auto &spec_out = hist.partials[sym];
    spec_out.resize(n_bins);
    for (size_t bin = 0; bin < n_bins; ++bin) {
      spec_out[bin] = static_cast<real_t>(vals[bin] * inv_area);
    }
  }

  hist.title = "Harmonic Phonon Density of States";
  hist.x_label = "Phonon Energy";
  hist.y_label = "g(ω)";
  hist.x_unit = "meV";
  hist.y_unit = "meV^-1";
  hist.description = "Gaussian-broadened harmonic phonon DOS from frozen-phonon force constants.";
  hist.file_suffix = "_phonon_dos";
  hist.compute_count = 1;
  return hist;
}

void applySquareSymmetricASR(std::vector<double> &force_constants, size_t n_atoms) noexcept {
  const size_t dim = 3 * n_atoms;
  const double inv_n = 1.0 / static_cast<double>(n_atoms);

  std::vector<double> row_mean(n_atoms * 9, 0.0);
  std::vector<double> col_mean(n_atoms * 9, 0.0);
  std::array<double, 9> total_mean{};

  for (size_t atom_i = 0; atom_i < n_atoms; ++atom_i) {
    for (size_t atom_j = 0; atom_j < n_atoms; ++atom_j) {
      for (size_t alpha = 0; alpha < 3; ++alpha) {
        const size_t row = 3 * atom_i + alpha;
        for (size_t beta = 0; beta < 3; ++beta) {
          const double val = force_constants[row * dim + (3 * atom_j + beta)];
          const size_t ab_idx = alpha * 3 + beta;
          row_mean[atom_i * 9 + ab_idx] += val * inv_n;
          col_mean[atom_j * 9 + ab_idx] += val * inv_n;
          total_mean.at(ab_idx) += val * inv_n * inv_n;
        }
      }
    }
  }

  for (size_t atom_i = 0; atom_i < n_atoms; ++atom_i) {
    for (size_t atom_j = 0; atom_j < n_atoms; ++atom_j) {
      for (size_t alpha = 0; alpha < 3; ++alpha) {
        const size_t row = 3 * atom_i + alpha;
        for (size_t beta = 0; beta < 3; ++beta) {
          const size_t ab_idx = alpha * 3 + beta;
          force_constants[row * dim + (3 * atom_j + beta)] -=
              row_mean[atom_i * 9 + ab_idx] + col_mean[atom_j * 9 + ab_idx] - total_mean.at(ab_idx);
        }
      }
    }
  }
}

void applySupercellSelfTermASR(std::vector<double> &force_constants, size_t n_prim,
                               size_t n_super) noexcept {
  const size_t cols = 3 * n_super;
  for (size_t atom_i = 0; atom_i < n_prim; ++atom_i) {
    for (size_t alpha = 0; alpha < 3; ++alpha) {
      const size_t row = 3 * atom_i + alpha;
      for (size_t beta = 0; beta < 3; ++beta) {
        double sum = 0.0;
        for (size_t atom_j = 0; atom_j < n_super; ++atom_j) {
          sum += force_constants[row * cols + (3 * atom_j + beta)];
        }
        force_constants[row * cols + (3 * atom_i + beta)] -= sum;
      }
    }
  }
}

void evaluateForceConstantRow(const correlation::core::Cell &supercell,
                              const correlation::mlip::MLIPInterface &model,
                              FiniteDifferenceScheme scheme, double delta,
                              std::span<const correlation::math::Vector3<real_t>> f_eq,
                              std::span<const double> fermi_eq, real_t electronic_temp_k,
                              size_t dof, double *row_out, double &fermi_grad_out,
                              double &fermi_mid_out, std::atomic<bool> &has_ldos_out) {
  const size_t n_super = supercell.atomCount();
  const size_t atom_i = dof / 3;
  const size_t alpha = dof % 3;

  correlation::core::Cell displaced = supercell;
  const auto orig_pos = displaced.atoms()[atom_i].position();

  auto pos_plus = orig_pos;
  pos_plus[alpha] = static_cast<real_t>(static_cast<double>(orig_pos[alpha]) + delta);
  displaced.atoms()[atom_i].setPosition(pos_plus);
  const auto out_plus = model.evaluate(displaced);
  if (out_plus.forces.size() != n_super) {
    throw std::runtime_error("FrozenPhononCalculator: MLIP force count mismatch on +delta.");
  }

  const bool ldos_present = out_plus.ldos_bins > 0 && !out_plus.ldos.empty();
  const double fermi_plus =
      ldos_present ? evaluateAtomFermiDos(out_plus, atom_i, electronic_temp_k) : 0.0;
  const double ec_plus = ldos_present ? evaluateAtomBandCenter(out_plus, atom_i) : 0.0;

  if (scheme == FiniteDifferenceScheme::Central) {
    auto pos_minus = orig_pos;
    pos_minus[alpha] = static_cast<real_t>(static_cast<double>(orig_pos[alpha]) - delta);
    displaced.atoms()[atom_i].setPosition(pos_minus);
    const auto out_minus = model.evaluate(displaced);
    if (out_minus.forces.size() != n_super) {
      throw std::runtime_error("FrozenPhononCalculator: MLIP force count mismatch on -delta.");
    }
    const double inv_2d = -0.5 / delta;
    for (size_t atom_j = 0; atom_j < n_super; ++atom_j) {
      for (size_t beta = 0; beta < 3; ++beta) {
        const double delta_f = static_cast<double>(out_plus.forces[atom_j][beta]) -
                               static_cast<double>(out_minus.forces[atom_j][beta]);
        row_out[3 * atom_j + beta] = delta_f * inv_2d;
      }
    }
    if (ldos_present && out_minus.ldos_bins > 0 && !out_minus.ldos.empty()) {
      const double fermi_minus = evaluateAtomFermiDos(out_minus, atom_i, electronic_temp_k);
      fermi_grad_out = computeAllSiteBandCenterGrad(
          out_plus, out_minus, {.atom_i = atom_i, .n_atoms = n_super, .delta = delta});
      fermi_mid_out = 0.5 * (fermi_plus + fermi_minus);
      has_ldos_out.store(true, std::memory_order_relaxed);
    }
    return;
  }

  const double inv_d = -1.0 / delta;
  for (size_t atom_j = 0; atom_j < n_super; ++atom_j) {
    for (size_t beta = 0; beta < 3; ++beta) {
      const double delta_f = static_cast<double>(out_plus.forces[atom_j][beta]) -
                             static_cast<double>(f_eq[atom_j][beta]);
      row_out[3 * atom_j + beta] = delta_f * inv_d;
    }
  }
  if (ldos_present && atom_i < fermi_eq.size()) {
    fermi_grad_out = (ec_plus - fermi_eq[atom_i]) / delta;
    fermi_mid_out = fermi_plus;
    has_ldos_out.store(true, std::memory_order_relaxed);
  }
}

[[nodiscard]] bool canParallelizeDisplacements(size_t rows,
                                               const mlip::MLIPInterface &model) noexcept {
  return (rows >= 6) && (dynamic_cast<const mlip::TorchGNNModel *>(&model) == nullptr);
}

[[nodiscard]] DisplacementCapture
captureDisplacements(const SupercellMapping &mapping, const correlation::mlip::MLIPInterface &model,
                     const FrozenPhononParams &params, const std::atomic<bool> *cancel_flag,
                     const std::function<void(float, const std::string &)> &progress_callback) {
  const size_t n_prim = mapping.num_prim_atoms;
  const size_t n_super = mapping.supercell.atomCount();
  if (n_prim == 0 || n_super == 0) {
    throw std::invalid_argument("FrozenPhononCalculator: empty supercell mapping.");
  }

  const auto delta = static_cast<double>(params.displacement_step);
  if (!(delta > 0.0) || !std::isfinite(delta)) {
    throw std::invalid_argument("FrozenPhononCalculator: displacement_step must be positive.");
  }

  const size_t rows = 3 * n_prim;
  const size_t cols = 3 * n_super;
  DisplacementCapture capture;
  capture.force_constants.assign(rows * cols, 0.0);
  capture.fermi_dos_gradients.assign(rows, 0.0);
  std::vector<double> dof_fermi_mid(rows, 0.0);

  std::vector<correlation::math::Vector3<real_t>> f_eq;
  std::vector<double> fermi_eq;
  if (params.diff_scheme == FiniteDifferenceScheme::Forward) {
    const auto eq_out = model.evaluate(mapping.supercell);
    if (eq_out.forces.size() != n_super) {
      throw std::runtime_error("FrozenPhononCalculator: MLIP force count mismatch.");
    }
    f_eq = eq_out.forces;
    if (params.compute_eliashberg && eq_out.ldos_bins > 0 && !eq_out.ldos.empty()) {
      fermi_eq.resize(n_prim, 0.0);
      for (size_t idx = 0; idx < n_prim; ++idx) {
        fermi_eq[idx] = evaluateAtomBandCenter(eq_out, idx);
      }
    }
  }

  std::atomic<bool> has_ldos{false};
  std::atomic<size_t> completed_dofs{0};
  const auto eval_dof = [&](size_t dof) {
    if (isCancelled(cancel_flag)) {
      return;
    }
    evaluateForceConstantRow(mapping.supercell, model, params.diff_scheme, delta, f_eq, fermi_eq,
                             params.electronic_temp_k, dof,
                             capture.force_constants.data() + dof * cols,
                             capture.fermi_dos_gradients[dof], dof_fermi_mid[dof], has_ldos);
    const size_t done = completed_dofs.fetch_add(1, std::memory_order_relaxed) + 1;
    if (progress_callback) {
      const float frac = 0.85F * static_cast<float>(done) / static_cast<float>(rows);
      progress_callback(frac, "Frozen Phonon MLIP: " + std::to_string(done) + " / " +
                                  std::to_string(rows) + " displacements");
    }
  };

  // TorchGNNModel uses internal LibTorch parallelism and is not thread-safe under outer TBB
  // fan-out on a shared TorchScript module; run displacements sequentially for TorchGNNModel.
  if (canParallelizeDisplacements(rows, model)) {
    tbb::parallel_for(size_t{0}, rows, eval_dof);
  } else {
    for (size_t dof = 0; dof < rows; ++dof) {
      eval_dof(dof);
    }
  }

  FrozenPhononCalculator::enforceSymmetryAndASR(capture.force_constants, n_prim, n_super,
                                                params.symmetrize_fc, params.enforce_asr);
  capture.has_ldos = params.compute_eliashberg && has_ldos.load(std::memory_order_relaxed);
  if (capture.has_ldos) {
    capture.atom_fermi_dos.assign(n_prim, 0.0);
    for (size_t atom = 0; atom < n_prim; ++atom) {
      capture.atom_fermi_dos[atom] = (dof_fermi_mid[3 * atom + 0] + dof_fermi_mid[3 * atom + 1] +
                                      dof_fermi_mid[3 * atom + 2]) /
                                     3.0;
    }
  }
  return capture;
}

[[nodiscard]] PhononModeSet solveGammaDynamicalMatrix(const SupercellMapping &mapping,
                                                      std::span<const double> force_constants,
                                                      std::span<const double> inv_sqrt_mass,
                                                      bool compute_vectors) {
  const size_t n_prim = mapping.num_prim_atoms;
  const size_t n_super = mapping.supercell.atomCount();
  const size_t dim = 3 * n_prim;
  const size_t cols = 3 * n_super;

  std::vector<double> dyn(dim * dim, 0.0);
  for (size_t p_i = 0; p_i < n_prim; ++p_i) {
    for (size_t s_j = 0; s_j < n_super; ++s_j) {
      const size_t p_j = mapping.super_to_prim_atom[s_j];
      const double mass_fac = inv_sqrt_mass[p_i] * inv_sqrt_mass[p_j];
      for (size_t alpha = 0; alpha < 3; ++alpha) {
        const size_t fc_row = (3 * p_i + alpha) * cols;
        const size_t d_row = (3 * p_i + alpha) * dim;
        for (size_t beta = 0; beta < 3; ++beta) {
          dyn[d_row + (3 * p_j + beta)] += force_constants[fc_row + (3 * s_j + beta)] * mass_fac;
        }
      }
    }
  }

  const auto eig = correlation::math::solveRealSymmetric(dyn, dim, compute_vectors);
  PhononModeSet result;
  result.frequencies_thz.resize(dim);
  result.frequencies_mev.resize(dim);
  for (size_t mode = 0; mode < dim; ++mode) {
    result.frequencies_thz[mode] = eigenvalueToTHz(eig.eigenvalues[mode]);
    result.frequencies_mev[mode] = result.frequencies_thz[mode] * K_THZ_TO_MEV;
  }
  if (compute_vectors) {
    result.eigenvectors.resize(dim * dim);
    for (size_t idx = 0; idx < dim * dim; ++idx) {
      result.eigenvectors[idx] = std::complex<double>{eig.eigenvectors[idx], 0.0};
    }
    result.participation_ratios = computeParticipationRatios(result.eigenvectors, n_prim);
  }
  return result;
}

[[nodiscard]] PhononModeSet solveGeneralQDynamicalMatrix(
    const correlation::core::Cell &prim, const SupercellMapping &mapping,
    std::span<const double> force_constants, std::span<const double> inv_sqrt_mass,
    const correlation::math::Vector3<double> &q_frac, bool compute_vectors) {
  const size_t n_prim = mapping.num_prim_atoms;
  const size_t n_super = mapping.supercell.atomCount();
  const size_t dim = 3 * n_prim;
  const size_t cols = 3 * n_super;

  const correlation::math::Matrix3<double> super_lat(mapping.supercell.latticeVectors());
  const correlation::math::Matrix3<double> prim_inv_lat(prim.inverseLatticeVectors());
  const auto &super_atoms = mapping.supercell.atoms();

  std::vector<std::complex<double>> dyn_c(dim * dim, {0.0, 0.0});
  for (size_t p_i = 0; p_i < n_prim; ++p_i) {
    const correlation::math::Vector3<double> pos_i(super_atoms[p_i].position());
    for (size_t s_j = 0; s_j < n_super; ++s_j) {
      const size_t p_j = mapping.super_to_prim_atom[s_j];
      const correlation::math::Vector3<double> diff =
          correlation::math::Vector3<double>(super_atoms[s_j].position()) - pos_i;
      const auto phase = computeMinImagePhase(diff, super_lat, prim_inv_lat, q_frac);
      const auto weight = phase * (inv_sqrt_mass[p_i] * inv_sqrt_mass[p_j]);

      for (size_t alpha = 0; alpha < 3; ++alpha) {
        const size_t fc_row = (3 * p_i + alpha) * cols;
        const size_t d_row = (3 * p_i + alpha) * dim;
        for (size_t beta = 0; beta < 3; ++beta) {
          dyn_c[d_row + (3 * p_j + beta)] += force_constants[fc_row + (3 * s_j + beta)] * weight;
        }
      }
    }
  }

  // Explicitly enforce Hermiticity D(q) = 0.5 * (D(q) + D(q)^dagger) so non-conservative MLIP
  // direct-force heads cannot produce triangle-dependent eigenvalues.
  for (size_t row = 0; row < dim; ++row) {
    dyn_c[(row * dim) + row] = std::complex<double>(dyn_c[(row * dim) + row].real(), 0.0);
    for (size_t col = row + 1; col < dim; ++col) {
      const std::complex<double> avg =
          0.5 * (dyn_c[(row * dim) + col] + std::conj(dyn_c[(col * dim) + row]));
      dyn_c[(row * dim) + col] = avg;
      dyn_c[(col * dim) + row] = std::conj(avg);
    }
  }

  const auto eig = correlation::math::solveComplexHermitian(dyn_c, dim, compute_vectors);
  PhononModeSet result;
  result.q_fractional = q_frac;
  result.frequencies_thz.resize(dim);
  result.frequencies_mev.resize(dim);
  for (size_t mode = 0; mode < dim; ++mode) {
    result.frequencies_thz[mode] = eigenvalueToTHz(eig.eigenvalues[mode]);
    result.frequencies_mev[mode] = result.frequencies_thz[mode] * K_THZ_TO_MEV;
  }
  if (compute_vectors) {
    result.eigenvectors = eig.eigenvectors;
    result.participation_ratios = computeParticipationRatios(result.eigenvectors, n_prim);
  }
  return result;
}

} // namespace

bool FrozenPhononCalculator::isConfigured() const {
  return model_ != nullptr || !correlation::mlip::OrbV3GNNModel::findDefaultModelPath().empty();
}

SupercellMapping FrozenPhononCalculator::buildSupercell(const correlation::core::Cell &prim,
                                                        std::array<int, 3> dims) {
  if (prim.isEmpty()) {
    throw std::invalid_argument("FrozenPhononCalculator::buildSupercell: primitive cell is empty.");
  }
  if (dims[0] <= 0 || dims[1] <= 0 || dims[2] <= 0) {
    throw std::invalid_argument("FrozenPhononCalculator::buildSupercell: dimensions must be >= 1.");
  }

  const auto &lat = prim.latticeVectors();
  const correlation::math::Vector3<real_t> super_a = lat[0] * static_cast<real_t>(dims[0]);
  const correlation::math::Vector3<real_t> super_b = lat[1] * static_cast<real_t>(dims[1]);
  const correlation::math::Vector3<real_t> super_c = lat[2] * static_cast<real_t>(dims[2]);

  SupercellMapping mapping;
  mapping.supercell = correlation::core::Cell(super_a, super_b, super_c);
  mapping.dims = dims;
  mapping.num_prim_atoms = prim.atomCount();

  const size_t total_atoms = mapping.num_prim_atoms * static_cast<size_t>(dims[0]) *
                             static_cast<size_t>(dims[1]) * static_cast<size_t>(dims[2]);
  mapping.super_to_prim_atom.reserve(total_atoms);
  mapping.super_cell_idx.reserve(total_atoms);

  for (int cell_a = 0; cell_a < dims[0]; ++cell_a) {
    for (int cell_b = 0; cell_b < dims[1]; ++cell_b) {
      for (int cell_c = 0; cell_c < dims[2]; ++cell_c) {
        const correlation::math::Vector3<real_t> shift = lat[0] * static_cast<real_t>(cell_a) +
                                                         lat[1] * static_cast<real_t>(cell_b) +
                                                         lat[2] * static_cast<real_t>(cell_c);
        for (size_t prim_idx = 0; prim_idx < mapping.num_prim_atoms; ++prim_idx) {
          const auto &atom = prim.atoms()[prim_idx];
          mapping.supercell.addAtom(atom.element().symbol, atom.position() + shift);
          mapping.super_to_prim_atom.push_back(prim_idx);
          mapping.super_cell_idx.push_back({cell_a, cell_b, cell_c});
        }
      }
    }
  }
  return mapping;
}

std::vector<double> FrozenPhononCalculator::computeForceConstants(
    const SupercellMapping &mapping, const correlation::mlip::MLIPInterface &model,
    const FrozenPhononParams &params, const std::atomic<bool> *cancel_flag) {
  return captureDisplacements(mapping, model, params, cancel_flag, {}).force_constants;
}

void FrozenPhononCalculator::enforceSymmetryAndASR(std::vector<double> &force_constants,
                                                   size_t n_prim, size_t n_super, bool symmetrize,
                                                   bool enforce_asr) {
  const size_t rows = 3 * n_prim;
  const size_t cols = 3 * n_super;
  if (force_constants.size() != rows * cols || n_prim == 0 || n_super == 0) {
    return;
  }

  if (n_prim == n_super) {
    if (symmetrize) {
      for (size_t row = 0; row < rows; ++row) {
        for (size_t col = row + 1; col < cols; ++col) {
          const double avg =
              0.5 * (force_constants[row * cols + col] + force_constants[col * cols + row]);
          force_constants[row * cols + col] = avg;
          force_constants[col * cols + row] = avg;
        }
      }
    }
    if (enforce_asr) {
      applySquareSymmetricASR(force_constants, n_prim);
    }
  } else if (enforce_asr) {
    applySupercellSelfTermASR(force_constants, n_prim, n_super);
  }
}

PhononModeSet FrozenPhononCalculator::solveAtQPoint(
    const correlation::core::Cell &prim, const SupercellMapping &mapping,
    std::span<const double> force_constants, const correlation::math::Vector3<double> &q_frac,
    bool compute_vectors) {
  const size_t n_prim = mapping.num_prim_atoms;
  const size_t n_super = mapping.supercell.atomCount();
  const size_t dim = 3 * n_prim;
  const size_t cols = 3 * n_super;

  if (n_prim == 0 || force_constants.size() != dim * cols) {
    throw std::invalid_argument("FrozenPhononCalculator::solveAtQPoint: invalid force constants.");
  }

  const auto masses = collectAtomicMasses(prim);
  std::vector<double> inv_sqrt_mass(n_prim);
  for (size_t idx = 0; idx < n_prim; ++idx) {
    inv_sqrt_mass[idx] = 1.0 / std::sqrt(masses[idx]);
  }

  const bool is_gamma = (std::abs(q_frac.x()) < 1e-12 && std::abs(q_frac.y()) < 1e-12 &&
                         std::abs(q_frac.z()) < 1e-12);
  if (is_gamma) {
    return solveGammaDynamicalMatrix(mapping, force_constants, inv_sqrt_mass, compute_vectors);
  }
  return solveGeneralQDynamicalMatrix(prim, mapping, force_constants, inv_sqrt_mass, q_frac,
                                      compute_vectors);
}

std::vector<HarmonicThermodynamics>
FrozenPhononCalculator::computeThermodynamics(std::span<const PhononModeSet> q_modes, size_t n_prim,
                                              std::span<const real_t> temperatures_k,
                                              real_t freq_cutoff_thz) {
  std::vector<HarmonicThermodynamics> results;
  if (q_modes.empty() || n_prim == 0 || temperatures_k.empty()) {
    return results;
  }

  const double norm = 1.0 / (static_cast<double>(q_modes.size()) * static_cast<double>(n_prim));
  const auto cutoff = static_cast<double>(freq_cutoff_thz);
  results.reserve(temperatures_k.size());

  for (const real_t temp_r : temperatures_k) {
    const auto temp = static_cast<double>(temp_r);
    HarmonicThermodynamics thermo;
    thermo.temperature_k = temp;

    double zpe_sum = 0.0;
    double free_sum = 0.0;
    double internal_sum = 0.0;
    double entropy_sum = 0.0;
    double cv_sum = 0.0;

    for (const auto &modes : q_modes) {
      for (const double freq_thz : modes.frequencies_thz) {
        if (freq_thz <= cutoff) {
          continue;
        }
        const double hw_ev = freq_thz * K_THZ_TO_MEV * 1e-3;
        zpe_sum += 0.5 * hw_ev;

        if (temp <= 1e-9) {
          free_sum += 0.5 * hw_ev;
          internal_sum += 0.5 * hw_ev;
          continue;
        }

        const double kbt = K_KB_EV_PER_K * temp;
        const double beta_hw = hw_ev / kbt;
        if (beta_hw > 60.0) {
          free_sum += 0.5 * hw_ev;
          internal_sum += 0.5 * hw_ev;
        } else {
          const double exp_neg = std::exp(-beta_hw);
          const double log_term = std::log1p(-exp_neg);
          const double bose = exp_neg / (1.0 - exp_neg);
          free_sum += 0.5 * hw_ev + kbt * log_term;
          internal_sum += hw_ev * (0.5 + bose);
          entropy_sum += beta_hw * bose - log_term;
          const double half_arg = 0.5 * beta_hw;
          const double ratio = half_arg / std::sinh(half_arg);
          cv_sum += ratio * ratio;
        }
      }
    }

    thermo.zpe_ev_per_atom = zpe_sum * norm;
    thermo.free_energy_ev_per_atom = free_sum * norm;
    thermo.internal_energy_ev_per_atom = internal_sum * norm;
    thermo.entropy_kb_per_atom = entropy_sum * norm;
    thermo.heat_capacity_kb_per_atom = cv_sum * norm;
    results.push_back(thermo);
  }
  return results;
}

FrozenPhononResult FrozenPhononCalculator::calculateFromForceConstants(
    const correlation::core::Cell &prim, const SupercellMapping &mapping,
    std::span<const double> force_constants, const FrozenPhononParams &params,
    const std::atomic<bool> *cancel_flag) {
  FrozenPhononResult res;
  res.num_prim_atoms = mapping.num_prim_atoms;
  res.num_super_atoms = mapping.supercell.atomCount();
  res.force_constants.assign(force_constants.begin(), force_constants.end());

  const auto q_mesh_points = buildQMesh(params.q_mesh);
  std::vector<PhononModeSet> q_modes(q_mesh_points.size());

  const auto solve_q = [&](size_t idx) {
    if (isCancelled(cancel_flag)) {
      return;
    }
    q_modes[idx] = solveAtQPoint(prim, mapping, force_constants, q_mesh_points[idx],
                                 params.compute_eigenvectors);
  };

  if (q_mesh_points.size() >= 8) {
    tbb::parallel_for(size_t{0}, q_mesh_points.size(), solve_q);
  } else {
    for (size_t idx = 0; idx < q_mesh_points.size(); ++idx) {
      solve_q(idx);
    }
  }

  if (isCancelled(cancel_flag)) {
    return res;
  }

  res.gamma_modes = q_modes[0];
  const double imag_thresh = -static_cast<double>(params.frequency_cutoff_thz);
  for (const double freq : res.gamma_modes.frequencies_thz) {
    if (freq < imag_thresh) {
      ++res.imaginary_mode_count;
    }
  }

  res.phonon_dos = buildPhononDosHistogram(prim, q_modes, params);
  res.thermodynamics = computeThermodynamics(q_modes, res.num_prim_atoms, params.temperatures_k,
                                             params.frequency_cutoff_thz);

  if (!params.band_path.empty()) {
    res.dispersion =
        computeBandDispersion(prim, mapping, force_constants, params.band_path, cancel_flag);
  }
  return res;
}

FrozenPhononResult FrozenPhononCalculator::calculate(
    const correlation::core::Cell &cell, const FrozenPhononParams &params,
    const std::atomic<bool> *cancel_flag,
    const std::function<void(float, const std::string &)> &progress_callback) {
  if (cell.isEmpty()) {
    throw std::invalid_argument("FrozenPhononCalculator::calculate: input cell is empty.");
  }

  std::unique_ptr<correlation::mlip::MLIPInterface> owned_model;
  const correlation::mlip::MLIPInterface *active_model = params.model;
  const auto *orb_ptr = dynamic_cast<const correlation::mlip::OrbV3GNNModel *>(active_model);
  if (active_model == nullptr || (orb_ptr != nullptr && !orb_ptr->hasDirectForces())) {
    owned_model = createDefaultForceModel();
    active_model = owned_model.get();
  }

  const auto mapping = buildSupercell(cell, params.supercell_dims);
  auto capture =
      captureDisplacements(mapping, *active_model, params, cancel_flag, progress_callback);
  if (isCancelled(cancel_flag)) {
    return {};
  }

  if (progress_callback) {
    progress_callback(0.88F, "Diagonalizing dynamical matrices & building DOS...");
  }
  auto res =
      calculateFromForceConstants(cell, mapping, capture.force_constants, params, cancel_flag);
  if (isCancelled(cancel_flag)) {
    return res;
  }

  if (capture.has_ldos) {
    const auto q_mesh_points = buildQMesh(params.q_mesh);
    std::vector<PhononModeSet> q_modes(q_mesh_points.size());
    const auto solve_q = [&](size_t idx) {
      q_modes[idx] = solveAtQPoint(cell, mapping, capture.force_constants, q_mesh_points[idx],
                                   params.compute_eigenvectors);
    };
    if (q_mesh_points.size() >= 8) {
      tbb::parallel_for(size_t{0}, q_mesh_points.size(), solve_q);
    } else {
      for (size_t idx = 0; idx < q_mesh_points.size(); ++idx) {
        solve_q(idx);
      }
    }

    res.fermi_dos_gradients = std::move(capture.fermi_dos_gradients);
    res.atom_fermi_dos = std::move(capture.atom_fermi_dos);
    res.eliashberg_a2f = buildJointEliashbergHistogram(
        cell, q_modes, res.phonon_dos, res.fermi_dos_gradients, res.atom_fermi_dos, params);
    if (const auto it_tot = res.eliashberg_a2f.partials.find("Total");
        it_tot != res.eliashberg_a2f.partials.end()) {
      res.superconducting = EliashbergCalculator::computeFromSpectrum(
          res.eliashberg_a2f.bins, it_tot->second, params.mu_star, params.omega_min_mev);
    }
  }

  if (progress_callback) {
    progress_callback(1.0F, "Frozen phonon analysis complete.");
  }
  return res;
}

void FrozenPhononCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions &dists,
    const correlation::analysis::AnalysisSettings &settings) const {
  if (!isConfigured()) {
    return;
  }

  FrozenPhononParams params;
  params.model = model_;
  params.displacement_step = settings.phonon_disp_step;
  params.supercell_dims = settings.phonon_supercell;
  params.q_mesh = settings.phonon_q_mesh;
  params.dos_sigma_mev = settings.phonon_dos_sigma_mev;
  params.mu_star = settings.eliashberg_mu_star;
  params.electronic_temp_k = settings.ldos_electronic_temp_k;

  std::unique_ptr<correlation::mlip::MLIPInterface> owned_model;
  const bool explicit_request =
      (settings.mlip_backend != correlation::mlip::MLIPBackend::Auto) ||
      !settings.mlip_model_path.empty();
  if (params.model == nullptr && explicit_request) {
    const correlation::mlip::MLIPModelConfig cfg{
        .backend = settings.mlip_backend,
        .model_path = settings.mlip_model_path,
        .device = settings.mlip_device,
        .cutoff = settings.mlip_cutoff,
    };
    auto created = correlation::mlip::MLIPModelFactory::create(cfg);
    if (!created) {
      throw std::runtime_error(created.error());
    }
    owned_model = std::move(*created);
    params.model = owned_model.get();
  }

  auto result = calculate(dists.cell(), params, settings.cancel_flag, settings.progress_callback);
  if (!result.phonon_dos.bins.empty()) {
    dists.addHistogram("Phonon_DOS", std::move(result.phonon_dos));
  }
  if (!result.eliashberg_a2f.bins.empty()) {
    dists.addHistogram("Phonon_a2F", std::move(result.eliashberg_a2f));
  }
  if (result.superconducting.has_eliashberg) {
    dists.setSuperconductingDiagnostics(result.superconducting);
  }
}

} // namespace correlation::calculators
