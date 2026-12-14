/**
 * @file CorrelationEngine.cpp
 * @brief Implementation of analysis pipeline orchestration engine.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/CorrelationEngine.hpp"
#include "analysis/DynamicsAnalyzer.hpp"
#include "analysis/TrajectoryAnalyzer.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/ml/EliashbergCalculator.hpp"
#include "calculators/ml/FrozenPhononCalculator.hpp"
#include "calculators/ml/MLIPCalculator.hpp"
#include "calculators/order/HyperuniformityCalculator.hpp"
#include "calculators/scattering/TDOSCalculator.hpp"
#include "math/Constants.hpp"
#include "mlip/MLIPModelFactory.hpp"

#include <iostream>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdexcept>
#include <string>

namespace correlation::analysis {

namespace {

[[nodiscard]] std::string_view validateHistogramSettings(const AnalysisSettings &settings) {
  if (settings.r_max <= 0.0) {
    return "Error: r_max must be strictly positive.";
  }
  if (settings.r_max > correlation::math::MAX_CUTOFF_RADIUS) {
    return "Error: r_max exceeds safe maximum radius.";
  }
  if (settings.r_bin_width <= 0.0) {
    return "Error: r_bin_width must be strictly positive.";
  }
  if (settings.r_bin_width >= settings.r_max) {
    return "Error: r_bin_width must be strictly less than r_max.";
  }
  if (settings.q_max <= 0.0) {
    return "Error: q_max must be strictly positive.";
  }
  if (settings.q_bin_width <= 0.0) {
    return "Error: q_bin_width must be strictly positive.";
  }
  if (settings.q_bin_width >= settings.q_max) {
    return "Error: q_bin_width must be strictly less than q_max.";
  }
  if (settings.r_int_max <= 0.0) {
    return "Error: r_int_max must be strictly positive.";
  }
  return {};
}

[[nodiscard]] std::string_view validateAngularSettings(const AnalysisSettings &settings) {
  if (settings.angle_bin_width <= 0.0) {
    return "Error: angle_bin_width must be strictly positive.";
  }
  if (settings.angle_bin_width > 180.0) {
    return "Error: angle_bin_width must be at most 180.0 degrees.";
  }
  if (settings.dihedral_bin_width <= 0.0) {
    return "Error: dihedral_bin_width must be strictly positive.";
  }
  if (settings.dihedral_bin_width > 360.0) {
    return "Error: dihedral_bin_width must be at most 360.0 degrees.";
  }
  return {};
}

[[nodiscard]] std::string_view validateSimulationSettings(const CorrelationEngineConfig &config) {
  if (config.time_step <= 0.0) {
    return "Error: time_step must be strictly positive.";
  }
  if (config.settings.max_ring_size < 3) {
    return "Error: max_ring_size must be an integer >= 3.";
  }
  if (config.settings.hyperuniformity_samples == 0) {
    return "Error: hyper_samples must be strictly positive.";
  }
  if (config.settings.vacf_max_lag < -1 || config.settings.vacf_max_lag == 0) {
    return "Error: vacf_max_lag must be -1 (auto) or strictly positive.";
  }
  if (config.settings.vdos_zero_pad == 0) {
    return "Error: vdos_zero_pad must be at least 1.";
  }
  if (config.max_frame < -1) {
    return "Error: max_frame cannot be less than -1.";
  }
  if (config.max_frame >= 0 && config.min_frame > config.max_frame) {
    return "Error: min_frame cannot be greater than max_frame.";
  }
  return {};
}

[[nodiscard]] std::string_view validateSmoothingSettings(const AnalysisSettings &settings) {
  if (settings.smoothing && settings.smoothing_sigma <= 0.0) {
    return "Error: smoothing_sigma must be strictly positive when smoothing is enabled.";
  }
  if (settings.smoothing_sigma < 0.0) {
    return "Error: smoothing_sigma cannot be negative.";
  }
  if (settings.lef_cutoff <= 0.0) {
    return "Error: lef_cutoff must be strictly positive.";
  }
  if (settings.lef_sigma <= 0.0) {
    return "Error: lef_sigma must be strictly positive.";
  }
  if (settings.ldos_broadening_sigma < 0.0) {
    return "Error: ldos_broadening_sigma cannot be negative.";
  }
  if (settings.ldos_electronic_temp_k < 0.0) {
    return "Error: ldos_electronic_temp_k cannot be negative.";
  }
  if (settings.eliashberg_mu_star < 0.0 || settings.eliashberg_mu_star >= 0.5) {
    return "Error: eliashberg_mu_star must lie in [0.0, 0.5).";
  }
  if (settings.eliashberg_disp_step <= 0.0) {
    return "Error: eliashberg_disp_step must be strictly positive.";
  }
  return {};
}

[[nodiscard]] std::string_view validateBondCutoffs(const BondCutoffMatrix &cutoffs) {
  for (const auto &row : cutoffs) {
    for (const auto &range : row) {
      if (range.min_sq < 0.0 || range.max_sq < 0.0) {
        return "Error: Bond cutoff bounds cannot be negative.";
      }
      if (range.min_sq > range.max_sq) {
        return "Error: Minimum bond cutoff cannot be greater than maximum bond cutoff.";
      }
    }
  }
  return {};
}

void configureTrajectory(correlation::core::Trajectory &trajectory,
                         const CorrelationEngineConfig &config, size_t &start_f) {
  if (!config.bond_cutoffs.empty()) {
    trajectory.setBondCutoffs(config.bond_cutoffs);
  } else if (trajectory.getBondCutoffs().empty()) {
    trajectory.precomputeBondCutoffs();
  }

  start_f = config.min_frame >= 0 ? static_cast<size_t>(config.min_frame) : 0;
  if (start_f >= trajectory.getFrameCount()) {
    start_f = 0;
  }
  trajectory.setTimeStep(config.time_step);
}

bool requiresVelocities(const AnalysisSettings &settings) {
  const auto &factory_calcs =
      ::correlation::calculators::CalculatorFactory::instance().getCalculators();
  for (const auto &calc : factory_calcs) {
    const bool is_active =
        settings.isActive(calc->getName()) || settings.isActive(calc->getShortName());
    if (calc->isTrajectoryCalculator() && calc->isConfigured() && is_active &&
        (calc->getShortName() == "VACF" || calc->getName() == "VACF" ||
         calc->getName() == "Velocity Autocorrelation Function" || calc->getShortName() == "VDOS" ||
         calc->getShortName() == "vDoS" || calc->getName() == "Vibrational Density of States" ||
         calc->getName() == "vDoS" || calc->getShortName() == "a2F" ||
         calc->getName() == "Eliashberg Spectral Function")) {
      return true;
    }
  }
  return false;
}

class ScopedMLIPModelBinder {
public:
  explicit ScopedMLIPModelBinder(const AnalysisSettings &settings) {
    const bool wants_tdos =
        settings.isActive("TDOS") || settings.isActive("Total Density of States (TDOS)");
    const bool wants_mlip =
        settings.isActive("MLIP") || settings.isActive("ML Interatomic Potential (ORB-v3)");
    const bool wants_eliashberg =
        settings.isActive("a2F") || settings.isActive("Eliashberg Spectral Function");
    const bool wants_phonon =
        settings.isActive("Phonon") || settings.isActive("Frozen Phonon (Harmonic)");
    if (!wants_tdos && !wants_mlip && !wants_eliashberg && !wants_phonon) {
      return;
    }

    const auto &calcs = ::correlation::calculators::CalculatorFactory::instance().getCalculators();
    for (const auto &calc : calcs) {
      bindIfNeeded(calc.get(), settings, tdos_calc_);
      bindIfNeeded(calc.get(), settings, mlip_calc_);
      bindIfNeeded(calc.get(), settings, eliashberg_calc_);
      bindIfNeeded(calc.get(), settings, phonon_calc_);
    }
  }

  ~ScopedMLIPModelBinder() {
    if (tdos_calc_ != nullptr) {
      tdos_calc_->setModel(nullptr);
    }
    if (mlip_calc_ != nullptr) {
      mlip_calc_->setModel(nullptr);
    }
    if (eliashberg_calc_ != nullptr) {
      eliashberg_calc_->setModel(nullptr);
    }
    if (phonon_calc_ != nullptr) {
      phonon_calc_->setModel(nullptr);
    }
  }

  ScopedMLIPModelBinder(const ScopedMLIPModelBinder &) = delete;
  ScopedMLIPModelBinder &operator=(const ScopedMLIPModelBinder &) = delete;
  ScopedMLIPModelBinder(ScopedMLIPModelBinder &&) = delete;
  ScopedMLIPModelBinder &operator=(ScopedMLIPModelBinder &&) = delete;

private:
  template <typename CalcT>
  void bindIfNeeded(::correlation::calculators::BaseCalculator *calc,
                    const AnalysisSettings &settings, CalcT *&slot) {
    if (auto *typed = dynamic_cast<CalcT *>(calc);
        typed != nullptr && typed->getModel() == nullptr) {
      ensureModelLoaded(settings);
      if (owned_model_) {
        slot = typed;
        slot->setModel(owned_model_.get());
      }
    }
  }

  void ensureModelLoaded(const AnalysisSettings &settings) {
    if (load_attempted_) {
      return;
    }
    load_attempted_ = true;

    const correlation::mlip::MLIPModelConfig cfg{
        .backend = settings.mlip_backend,
        .model_path = settings.mlip_model_path,
        .device = settings.mlip_device,
        .cutoff = settings.mlip_cutoff,
    };
    auto created = correlation::mlip::MLIPModelFactory::create(cfg);
    if (created) {
      owned_model_ = std::move(*created);
      return;
    }

    const bool explicit_request = (settings.mlip_backend != correlation::mlip::MLIPBackend::Auto) ||
                                  !settings.mlip_model_path.empty();
    if (explicit_request) {
      throw std::runtime_error(created.error());
    }
  }

  bool load_attempted_{false};
  std::unique_ptr<::correlation::mlip::MLIPInterface> owned_model_;
  ::correlation::calculators::TDOSCalculator *tdos_calc_{nullptr};
  ::correlation::calculators::MLIPCalculator *mlip_calc_{nullptr};
  ::correlation::calculators::EliashbergCalculator *eliashberg_calc_{nullptr};
  ::correlation::calculators::FrozenPhononCalculator *phonon_calc_{nullptr};
};

struct DynamicChainFlags {
  bool wants_vacf{false};
  bool wants_vdos{false};
  bool wants_eliashberg{false};
};

[[nodiscard]] DynamicChainFlags resolveDynamicChainFlags(const AnalysisSettings &settings) {
  const bool wants_eliashberg =
      settings.isActive("a2F") || settings.isActive("Eliashberg Spectral Function");
  const bool wants_vdos = wants_eliashberg || settings.isActive("VDOS") ||
                          settings.isActive("Vibrational Density of States") ||
                          settings.isActive("vDoS");
  const bool wants_vacf = wants_vdos || settings.isActive("VACF") ||
                          settings.isActive("Velocity Autocorrelation Function");
  return {.wants_vacf = wants_vacf, .wants_vdos = wants_vdos, .wants_eliashberg = wants_eliashberg};
}

} // namespace

std::expected<void, std::string>
CorrelationEngine::validateConfig(const CorrelationEngineConfig &config) {
  if (const auto err = validateHistogramSettings(config.settings); !err.empty()) {
    return std::unexpected(std::string(err));
  }
  if (const auto err = validateAngularSettings(config.settings); !err.empty()) {
    return std::unexpected(std::string(err));
  }
  if (const auto err = validateSimulationSettings(config); !err.empty()) {
    return std::unexpected(std::string(err));
  }
  if (const auto err = validateSmoothingSettings(config.settings); !err.empty()) {
    return std::unexpected(std::string(err));
  }
  if (const auto err = validateBondCutoffs(config.bond_cutoffs); !err.empty()) {
    return std::unexpected(std::string(err));
  }
  return {};
}

void CorrelationEngine::runTrajectoryCalculators(DistributionFunctions &distribution_functions,
                                                 correlation::core::Trajectory &trajectory,
                                                 const AnalysisSettings &settings) {
  if (requiresVelocities(settings)) {
    if (trajectory.getFrameCount() == 0) {
      throw std::runtime_error("VACF requires a trajectory with frames");
    }
    if (trajectory.getFrameCount() >= 2) {
      trajectory.calculateVelocities();
    }
  }

  const DynamicChainFlags flags = resolveDynamicChainFlags(settings);

  const auto &factory_calcs =
      ::correlation::calculators::CalculatorFactory::instance().getCalculators();
  const ::correlation::calculators::BaseCalculator *vacf_calc = nullptr;
  const ::correlation::calculators::BaseCalculator *vdos_calc = nullptr;
  const ::correlation::calculators::BaseCalculator *eliashberg_calc = nullptr;

  // Tier 1: Independent trajectory calculators (e.g. MSD) + capture VACF/VDOS/Eliashberg.
  for (const auto &calc : factory_calcs) {
    if (!calc->isTrajectoryCalculator() || calc->isFrameCalculator() || !calc->isConfigured()) {
      continue;
    }
    const auto sname = calc->getShortName();
    if (sname == "VACF") {
      vacf_calc = calc.get();
    } else if (sname == "VDOS") {
      vdos_calc = calc.get();
    } else if (sname == "a2F") {
      eliashberg_calc = calc.get();
    } else if (settings.isActive(calc->getName()) || settings.isActive(sname)) {
      calc->calculateTrajectory(distribution_functions, trajectory, settings);
    }
  }

  // Deterministic dependency chain: VACF -> VDOS -> Eliashberg (a2F).
  if (flags.wants_vacf && vacf_calc != nullptr) {
    vacf_calc->calculateTrajectory(distribution_functions, trajectory, settings);
  }
  if (flags.wants_vdos && vdos_calc != nullptr) {
    vdos_calc->calculateTrajectory(distribution_functions, trajectory, settings);
  }
  if (flags.wants_eliashberg && eliashberg_calc != nullptr) {
    eliashberg_calc->calculateTrajectory(distribution_functions, trajectory, settings);
  }
}

void CorrelationEngine::calculateDynamicProperties(DistributionFunctions &distribution_functions) {
  const auto &hists = distribution_functions.getAllHistograms();

  const auto it_msd = hists.find("MSD");
  if (it_msd != hists.end()) {
    const auto &hist = it_msd->second;
    const auto it_total = hist.partials.find("Total");
    if (it_total != hist.partials.end()) {
      real_t const d_msd =
          DynamicsAnalyzer::computeDiffusionCoefficientMSD(hist.bins, it_total->second);
      distribution_functions.setDiffusionCoefficientMSD(d_msd);
    }
  }

  const auto it_vacf = hists.find("VACF");
  if (it_vacf != hists.end()) {
    const auto &hist = it_vacf->second;
    const auto it_total = hist.partials.find("Total");
    if (it_total != hist.partials.end()) {
      real_t const d_vacf =
          DynamicsAnalyzer::computeDiffusionCoefficientVACF(hist.bins, it_total->second);
      distribution_functions.setDiffusionCoefficientVACF(d_vacf);
    }
  }

  auto it_norm = hists.find("vacf_normalized");
  if (it_norm == hists.end()) {
    it_norm = hists.find("Normalized VACF");
  }
  if (it_norm != hists.end()) {
    const auto &hist = it_norm->second;
    const auto it_total = hist.partials.find("Total");
    if (it_total != hist.partials.end()) {
      real_t const tau = DynamicsAnalyzer::computeRelaxationTime(hist.bins, it_total->second);
      distribution_functions.setRelaxationTime(tau);
      real_t deborah = 0.0;
      if (!hist.bins.empty() && hist.bins.back() > 0.0) {
        deborah = tau / hist.bins.back();
      }
      distribution_functions.setDeborahNumber(deborah);
    }
  }

  if (distribution_functions.getDiffusionCoefficientMSD() > 0.0) {
    std::cout << "Self-diffusion coefficient (from MSD): "
              << distribution_functions.getDiffusionCoefficientMSD() << " Å²/fs\n";
  }
  if (distribution_functions.getDiffusionCoefficientVACF() > 0.0) {
    std::cout << "Self-diffusion coefficient (from VACF): "
              << distribution_functions.getDiffusionCoefficientVACF() << " Å²/fs\n";
  }
  if (distribution_functions.getRelaxationTime() > 0.0) {
    std::cout << "Relaxation time (from VACF): " << distribution_functions.getRelaxationTime()
              << " fs\n";
    std::cout << "Deborah number: " << distribution_functions.getDeborahNumber() << '\n';
  }
}

void CorrelationEngine::calculateHyperuniformityDiagnostics(
    DistributionFunctions &distribution_functions) {
  const auto &hists = distribution_functions.getAllHistograms();
  HyperuniformityDiagnostics combined{};

  const auto it_sigma2 = hists.find("sigma2_N");
  if (it_sigma2 != hists.end()) {
    const auto &s2_hist = it_sigma2->second;
    const auto it_s2_total = s2_hist.partials.find("Total");
    if (it_s2_total != s2_hist.partials.end()) {
      std::span<const real_t> chi_span{};
      const auto it_chi = hists.find("chi_H");
      if (it_chi != hists.end()) {
        const auto it_chi_total = it_chi->second.partials.find("Total");
        if (it_chi_total != it_chi->second.partials.end()) {
          chi_span = it_chi_total->second;
        }
      }
      const auto real_diag = calculators::HyperuniformityCalculator::computeRealSpaceDiagnostics(
          s2_hist.bins, it_s2_total->second, chi_span);
      combined.variance_exponent_beta = real_diag.variance_exponent_beta;
      combined.asymptotic_chi_h = real_diag.asymptotic_chi_h;
      combined.has_real_space = real_diag.has_real_space;
    }
  }

  const auto it_sq = hists.find("S_q");
  if (it_sq != hists.end()) {
    const auto &sq_hist = it_sq->second;
    const auto it_sq_total = sq_hist.partials.find("Total");
    if (it_sq_total != sq_hist.partials.end()) {
      const auto recip_diag = calculators::HyperuniformityCalculator::computeReciprocalDiagnostics(
          sq_hist.bins, it_sq_total->second);
      combined.torquato_h_index = recip_diag.torquato_h_index;
      combined.low_q_exponent_alpha = recip_diag.low_q_exponent_alpha;
      combined.has_reciprocal_space = recip_diag.has_reciprocal_space;
    }
  }

  distribution_functions.setHyperuniformityDiagnostics(combined);

  if (combined.has_real_space || combined.has_reciprocal_space) {
    const auto verdict = calculators::HyperuniformityCalculator::classifyHyperuniformity(combined);
    std::cout << "Hyperuniformity check: " << verdict.label << '\n';
    if (combined.has_real_space) {
      std::cout << "  Variance scaling exponent β: " << combined.variance_exponent_beta
                << ", asymptotic χ_H(R_max): " << combined.asymptotic_chi_h << '\n';
    }
    if (combined.has_reciprocal_space) {
      std::cout << "  Torquato index H = S(0+)/S(q_peak): " << combined.torquato_h_index
                << ", low-q exponent α: " << combined.low_q_exponent_alpha << '\n';
    }
  }
}

std::expected<std::unique_ptr<DistributionFunctions>, std::string>
CorrelationEngine::runAnalysis(correlation::core::Trajectory &trajectory,
                               const CorrelationEngineConfig &config,
                               std::function<void(float, const std::string &)> progress_callback) {
#ifdef _OPENMP
  omp_set_max_active_levels(1);
#endif

  if (trajectory.getFrameCount() == 0) {
    return std::unexpected("Analysis aborted: No trajectory loaded.");
  }

  if (const auto validation_res = validateConfig(config); !validation_res.has_value()) {
    return std::unexpected(validation_res.error());
  }

  try {
    size_t start_f = 0;
    configureTrajectory(trajectory, config, start_f);

    const auto &active_cutoffs =
        !config.bond_cutoffs.empty() ? config.bond_cutoffs : trajectory.getBondCutoffs();

    if (progress_callback) {
      progress_callback(0.0F, "Starting analysis...");
    }

    const auto cb_structure = [&progress_callback](float /*p*/, const std::string &msg) {
      if (progress_callback) {
        progress_callback(0.0F, msg);
      }
    };

    const TrajectoryAnalyzer trajectory_analyzer(
        trajectory, config.settings.r_max, active_cutoffs, StartFrame{start_f},
        EndFrame{static_cast<size_t>(config.max_frame)}, true, cb_structure);

    const ScopedMLIPModelBinder mlip_binder(config.settings);

    const DynamicChainFlags traj_flags = resolveDynamicChainFlags(config.settings);
    const bool has_traj_mlip = traj_flags.wants_eliashberg && trajectory.getFrameCount() >= 2;
    const float frame_budget = has_traj_mlip ? 0.55F : 0.92F;

    const auto cb_frame = [&progress_callback, frame_budget](float progress,
                                                             const std::string &msg) {
      if (progress_callback) {
        progress_callback(std::clamp(progress, 0.0F, 1.0F) * frame_budget, msg);
      }
    };

    AnalysisSettings frame_settings = config.settings;
    if (progress_callback && trajectory_analyzer.getNumFrames() <= 1) {
      frame_settings.progress_callback = cb_frame;
    }

    auto dist_funcs = DistributionFunctions::computeMean(trajectory, trajectory_analyzer, start_f,
                                                         frame_settings, cb_frame);

    if (dist_funcs) {
      AnalysisSettings traj_settings = config.settings;
      if (progress_callback) {
        const float traj_span = 0.98F - frame_budget;
        traj_settings.progress_callback = [&progress_callback, frame_budget,
                                           traj_span](float progress, const std::string &msg) {
          progress_callback(frame_budget + std::clamp(progress, 0.0F, 1.0F) * traj_span, msg);
        };
      }
      runTrajectoryCalculators(*dist_funcs, trajectory, traj_settings);
      calculateDynamicProperties(*dist_funcs);
      calculateHyperuniformityDiagnostics(*dist_funcs);
      if (progress_callback) {
        progress_callback(1.0F, "Analysis complete.");
      }
    }

    return dist_funcs;
  } catch (const std::exception &e) {
    return std::unexpected(std::string("Error during analysis: ") + e.what());
  }
}

} // namespace correlation::analysis
