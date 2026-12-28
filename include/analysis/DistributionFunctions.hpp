/**
 * @file DistributionFunctions.hpp
 * @brief Manager for distribution function calculations (RDF, PAD, S(Q), etc.).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/AnalysisTypes.hpp"
#include "analysis/PerFrameDistributionStore.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Constants.hpp"
#include "math/Smoothing.hpp"
#include "mlip/MLIPModelFactory.hpp"

#include <atomic>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace correlation::analysis {

class TrajectoryAnalyzer;

/**
 * @brief Parameters for radial distribution function g(r) calculation.
 */
struct RDFParams {
  real_t r_max = static_cast<real_t>(20.0); ///< Maximum radius to calculate up to (Angstroms).
  real_t r_bin_width = static_cast<real_t>(0.05); ///< Width of each bin in Angstroms.
  real_t max_radius =
      correlation::math::MAX_CUTOFF_RADIUS; ///< Maximum allowable cutoff radius ceiling.
};

/**
 * @brief Trajectory-wide dynamic properties computed from time-series correlation functions.
 */
struct alignas(64) DynamicProperties {
  real_t diffusion_coefficient_msd{0.0};  ///< Self-diffusion coefficient from MSD (Å²/fs).
  real_t diffusion_coefficient_vacf{0.0}; ///< Self-diffusion coefficient from VACF (Å²/fs).
  real_t relaxation_time{0.0};            ///< Relaxation time from normalized VACF (fs).
  real_t deborah_number{0.0};             ///< Deborah number.
};

/**
 * @brief Scalar hyperuniformity diagnostics derived from σ²_N(R), χ_H(R), and S(Q).
 */
struct alignas(64) HyperuniformityDiagnostics {
  real_t variance_exponent_beta{0.0}; ///< Power-law slope β from σ²_N(R) ∝ R^β (≈2 HU, ≈3 Poisson).
  real_t asymptotic_chi_h{0.0};       ///< Large-R tail mean of χ_H(R) = σ²_N(R) / ⟨N(R)⟩.
  real_t torquato_h_index{0.0};       ///< Reciprocal-space index H = S(0⁺) / S(q_peak).
  real_t low_q_exponent_alpha{0.0};   ///< Low-q scaling exponent α from S(q) ∝ q^α.
  bool has_real_space{false};         ///< True when σ²_N(R) / χ_H(R) metrics were computed.
  bool has_reciprocal_space{false};   ///< True when S(Q) H-index / α metrics were computed.
};

/**
 * @brief Electronic structure diagnostics extracted from MLIP LDOS/TDOS spectra.
 */
struct alignas(64) ElectronicDiagnostics {
  real_t fermi_dos_total{0.0}; ///< Total DOS at the Fermi level N(E_F) (states/eV/atom).
  real_t band_gap{0.0};        ///< Electronic band gap E_g (eV; 0 for metallic systems).
  real_t vbm_energy{0.0};      ///< Valence band maximum relative to E_F (eV).
  real_t cbm_energy{0.0};      ///< Conduction band minimum relative to E_F (eV).
  std::map<std::string, real_t> fermi_dos_species; ///< Species-projected N_α(E_F).
  std::vector<real_t> per_atom_fermi_dos;          ///< Per-atom N_i(E_F) for 3D visualization.
  bool is_metallic{false};        ///< True when N(E_F) exceeds metallic threshold (E_g == 0).
  bool has_electronic_dos{false}; ///< True when electronic DOS diagnostics were populated.
};

/**
 * @brief Superconducting screening diagnostics derived from MLIP-VDOS Eliashberg α²F(ω).
 */
struct alignas(64) SuperconductingDiagnostics {
  real_t lambda{0.0};           ///< Electron-phonon coupling constant λ (dimensionless).
  real_t omega_log_mev{0.0};    ///< Logarithmic average phonon frequency ω_log (meV).
  real_t omega_log_k{0.0};      ///< Logarithmic average frequency ħω_log/k_B (K).
  real_t omega_2_mev{0.0};      ///< Root-mean-square frequency ω_2 (meV).
  real_t tc_mcmillan_k{0.0};    ///< McMillan critical temperature T_c estimate (K).
  real_t tc_allen_dynes_k{0.0}; ///< Allen-Dynes critical temperature T_c estimate (K).
  real_t mu_star{static_cast<real_t>(0.10)}; ///< Coulomb pseudopotential μ* used for T_c.
  bool has_eliashberg{false}; ///< True when Eliashberg α²F(ω) diagnostics were computed.
};

/**
 * @brief Parameters for X-Ray Diffraction (XRD) pattern calculation.
 */
struct XRDParams {
  real_t lambda = static_cast<real_t>(1.5406);  ///< X-ray wavelength in Angstroms.
  real_t theta_min = static_cast<real_t>(5.0);  ///< Minimum 2-theta angle in degrees.
  real_t theta_max = static_cast<real_t>(90.0); ///< Maximum 2-theta angle in degrees.
  real_t bin_width = static_cast<real_t>(1.0);  ///< Bin width for 2-theta in degrees.
  bool use_lorch_modification = false; ///< Apply Lorch sinc(pi*r/r_max) damping to g(r)->I(Q).
};

/**
 * @brief Configuration settings for distribution function analysis.
 */
struct AnalysisSettings {
  real_t r_max = static_cast<real_t>(20.0); ///< Maximum radius for RDF calculations (Angstroms).
  real_t r_bin_width =
      static_cast<real_t>(0.02);            ///< Bin width for radial distributions (Angstroms).
  real_t q_max = static_cast<real_t>(20.0); ///< Maximum momentum transfer for S(Q) (Angstroms^-1).
  real_t q_bin_width = static_cast<real_t>(0.02); ///< Bin width for S(Q) (Angstroms^-1).
  real_t r_int_max = static_cast<real_t>(10.0);   ///< Cutoff for integration-based properties.
  bool sq_exact_direct =
      false; ///< Force full direct reciprocal-space S(Q) for large cells (>= 1000 atoms).
  bool use_radical_voronoi = false; ///< Use polydisperse Radical (Laguerre) Voronoi tessellation.
  real_t angle_bin_width =
      static_cast<real_t>(1.0); ///< Bin width for bond angle distributions (degrees).
  real_t dihedral_bin_width =
      static_cast<real_t>(1.0);        ///< Bin width for dihedral distributions (degrees).
  size_t max_ring_size = 12;           ///< Maximum size of rings to search for.
  RingType ring_type = RingType::King; ///< Ring topology criterion (King or Franzblau).
  RingProjectionMode ring_projection_mode =
      RingProjectionMode::Direct;               ///< Network glass ring projection strategy.
  std::string ring_network_former;              ///< Network-former element symbol (e.g., "Si").
  std::string ring_bridging_element;            ///< Bridging element symbol (e.g., "O").
  real_t lef_cutoff = static_cast<real_t>(5.0); ///< Cutoff radius for local entropy integration.
  real_t lef_sigma =
      static_cast<real_t>(0.2); ///< Standard deviation for Gaussian smoothing in local entropy.
  real_t twf_chi_cut =
      static_cast<real_t>(0.7);           ///< Coherence threshold for Ten Wolde-Frenkel bonds.
  size_t twf_nconn_min = 7;               ///< Minimum coherent bonds for solid-like classification.
  size_t hyperuniformity_samples = 10000; ///< Number of random sample points for hyperuniformity.
  size_t frame_stride = 1;                ///< Sampling stride between frames (>= 1).
  bool populate_per_frame_store = true;   ///< Populate per-frame 1D curves for 3D viewer scrubbing.
  int vacf_max_lag = -1;                  ///< Maximum VACF lag frames (-1 = half trajectory).
  VDOSWindowType vdos_window =
      VDOSWindowType::Hann; ///< Time-domain window for VDOS cosine transform.
  size_t vdos_zero_pad = 4; ///< Zero-padding multiplier for VDOS FFT (>= 1).

  /// Maps calculator ID (e.g., "RDF", "SQ") to whether it is enabled.
  /// An empty map means all calculators are enabled by default.
  std::map<std::string, bool> active_calculators;

  /**
   * @brief Helper to check if a specific calculator is enabled.
   * @param calc_id The identifier of the calculator (e.g. "RDF").
   * @return True if active or if no active calculators are specified.
   */
  [[nodiscard]] bool isActive(std::string_view calc_id) const {
    if (active_calculators.empty()) {
      return true; // default: all enabled
    }
    const auto iter = active_calculators.find(std::string(calc_id));
    if (iter != active_calculators.end()) {
      return iter->second;
    }
    static const std::unordered_map<std::string_view, std::string_view> ALIAS_MAP = {
        {"Radial Distribution Function", "g(r), J(r), G(r)"},
        {"RDF", "g(r), J(r), G(r)"},
        {"Plane Angle Distribution", "PAD"},
        {"Plane-Angle Distribution", "PAD"},
        {"PAD(θ) Normalized", "PAD"},
        {"PAD(θ) RAW", "PAD"},
        {"PAD(Theta) Normalized", "PAD"},
        {"PAD(Theta) RAW", "PAD"},
        {"Dihedral Angle Distribution", "DAD"},
        {"Coordination Number", "CN"},
        {"Common Neighbor Analysis", "CNA"},
        {"Ring Size Distribution", "RD"},
        {"Cluster Size Distribution", "Cluster Analysis"},
        {"Hydrogen Bond Distribution", "Hydrogen Bond"},
        {"Static Structure Factor", "S(Q)"},
        {"X-Ray Diffraction", "XRD"},
        {"Local Entropy Fingerprint", "Local Entropy"},
        {"Ten Wolde-Frenkel", "TWF"},
        {"TWF", "TWF"},
        {"Hyperuniformity Diagnostics", "σ²_N(R), χ_H(R)"},
        {"Vibrational Density of States", "vDoS"},
        {"VDOS", "vDoS"},
        {"vDoS", "VDOS"},
        {"Total Density of States (TDOS)", "TDOS"},
        {"eDoS", "TDOS"},
        {"EDOS", "TDOS"},
        {"ML Interatomic Potential (ORB-v3)", "MLIP"},
        {"Eliashberg Spectral Function", "a2F"},
        {"Eliashberg", "a2F"},
        {"alpha2F", "a2F"},
        {"Frozen Phonon (Harmonic)", "Phonon"},
        {"FrozenPhonon", "Phonon"},
        {"phonon", "Phonon"},
    };
    if (const auto alias_it = ALIAS_MAP.find(calc_id); alias_it != ALIAS_MAP.end()) {
      if (const auto ait = active_calculators.find(std::string(alias_it->second));
          ait != active_calculators.end()) {
        return ait->second;
      }
    }
    return false;
  }

  bool smoothing = true; ///< Whether to apply post-processing smoothing.
  real_t smoothing_sigma = static_cast<real_t>(0.1); ///< Gaussian smoothing standard deviation.
  correlation::math::KernelType smoothing_kernel =
      correlation::math::KernelType::Gaussian; ///< The kernel to use for smoothing.

  std::atomic<bool> *cancel_flag = nullptr; ///< Pointer to a cancellation flag.
  /// Optional thread-safe progress callback for long-running (e.g. MLIP) calculators.
  std::function<void(float, const std::string &)> progress_callback;
  XRDParams xrd_params{}; ///< Parameters for XRD calculation.
  correlation::mlip::MLIPBackend mlip_backend =
      correlation::mlip::MLIPBackend::Auto; ///< MLIP inference backend (Auto, OrbV3, Mace,
                                            ///< TorchGNN).
  std::string mlip_model_path;              ///< Optional path to MLIP/LDOS model weight file.
  std::string mlip_device = "cpu";          ///< Target device for MLIP inference ("cpu", "cuda").
  real_t mlip_cutoff =
      static_cast<real_t>(0.0); ///< MLIP neighbor cutoff in Å (<= 0 uses model default).

  // Electronic LDOS / TDOS post-processing settings
  LDOSBroadeningKernel ldos_broadening_kernel =
      LDOSBroadeningKernel::None; ///< Additional LDOS spectral broadening kernel.
  real_t ldos_broadening_sigma = static_cast<real_t>(0.0); ///< Broadening width sigma/gamma (eV).
  real_t ldos_electronic_temp_k =
      static_cast<real_t>(300.0); ///< Electronic temperature for Fermi-Dirac N(E_F) smearing (K).
  real_t ldos_gap_threshold =
      static_cast<real_t>(1e-3); ///< DOS threshold (states/eV/atom) for band-gap edge detection.
  bool ldos_compute_idos = true; ///< Whether to compute companion Integrated DOS (IDOS) histogram.

  // Eliashberg α²F(ω) superconductivity estimation settings
  real_t eliashberg_mu_star =
      static_cast<real_t>(0.10); ///< Coulomb pseudopotential μ* for Allen-Dynes T_c.
  CouplingEstimationMode eliashberg_coupling_mode =
      CouplingEstimationMode::TrajectoryFluctuation; ///< Deformation-sensitivity estimator mode.
  real_t eliashberg_disp_step =
      static_cast<real_t>(0.02); ///< Finite-displacement perturbation amplitude (Å).

  // Frozen-phonon harmonic lattice dynamics settings
  real_t phonon_disp_step =
      static_cast<real_t>(0.01); ///< Finite-displacement step δ for force constants (Å).
  std::array<int, 3> phonon_supercell{1, 1, 1}; ///< Supercell replication (n_a, n_b, n_c).
  std::array<int, 3> phonon_q_mesh{1, 1, 1};    ///< Monkhorst-Pack q-mesh for Phonon DOS.
  real_t phonon_dos_sigma_mev =
      static_cast<real_t>(0.5); ///< Gaussian broadening width for Phonon DOS (meV).
};

// A structure to hold all data related to a single histogram.
/**
 * @brief Container for a single calculated distribution function.
 */
struct Histogram {
  std::vector<real_t> bins; ///< The x-axis values (radii, angles, etc.).
  std::string title;        ///< Descriptive title for the plot.
  std::string x_label;      ///< Label for the x-axis.
  std::string y_label;      ///< Label for the y-axis.
  std::string x_unit;       ///< Physical unit for the x-axis (e.g. "A").
  std::string y_unit;       ///< Physical unit for the y-axis (e.g. "A^-3").
  std::string description;  ///< Internal description of what this data represents.
  std::string file_suffix;  ///< Default suffix for saving this histogram to disk.

  /// Maps a partial key (e.g., "Si-O" or "Total") to its histogram values.
  std::map<std::string, std::vector<real_t>> partials;

  /// Maps a partial key to its smoothed histogram values.
  std::map<std::string, std::vector<real_t>> smoothed_partials;

  /// Maps a partial key to its unbiased sample variance across accumulated frames.
  /// Empty for single-frame histograms (compute_count <= 1).
  std::map<std::string, std::vector<real_t>> variances;

  /// Maps a partial key to its smoothed variance (smoothed_sigma^2) when smoothing is applied.
  std::map<std::string, std::vector<real_t>> smoothed_variances;

  /// Maps a partial key to its 16th-percentile lower envelope across accumulated frames.
  std::map<std::string, std::vector<real_t>> percentiles_low;

  /// Maps a partial key to its 84th-percentile upper envelope across accumulated frames.
  std::map<std::string, std::vector<real_t>> percentiles_high;

  /// Maps a partial key to its smoothed 16th-percentile lower envelope.
  std::map<std::string, std::vector<real_t>> smoothed_percentiles_low;

  /// Maps a partial key to its smoothed 84th-percentile upper envelope.
  std::map<std::string, std::vector<real_t>> smoothed_percentiles_high;

  int compute_count = 1; ///< Number of frames/contributions accumulated in this histogram.
};

/**
 * @brief Manages the calculation and storage of various distribution functions.
 *
 * This class includes methods for calculating:
 * - Radial Distribution Functions (RDF) g(r), J(r), G(r)
 * - Plane and Angle Distributions (PAD)
 * - Validation Autocorrelation Function (VACF)
 * - Vibrational Density of States (VDOS)
 * - Structure Factor S(Q)
 * - X-Ray Diffraction (XRD) patterns
 *
 * It acts as a container for all analysis results associated with a
 * correlation::core::Cell or correlation::core::Trajectory.
 */
class DistributionFunctions {
public:
  /** @name Constructors */
  ///@{

  /**
   * @brief Constructs a DistributionFunctions object sharing ownership of an immutable Cell.
   * @param cell Shared pointer to the cell (structure) being analyzed (zero-copy).
   * @param cutoff Optional cutoff radius for neighbor calculations (if not pre-computed).
   * @param bond_cutoffs Optional bond cutoffs for neighbor calculations.
   */
  explicit DistributionFunctions(std::shared_ptr<const correlation::core::Cell> cell,
                                 real_t cutoff = 0.0, BondCutoffMatrix bond_cutoffs = {});

  /**
   * @brief Constructs a DistributionFunctions object.
   * @param cell Cell (structure) being analyzed.
   * @param cutoff Optional cutoff radius for neighbor calculations (if not pre
   * computed).
   * @param bond_cutoffs Optional bond cutoffs for neighbor calculations.
   */
  explicit DistributionFunctions(correlation::core::Cell cell, real_t cutoff = 0.0,
                                 BondCutoffMatrix bond_cutoffs = {});

  /**
   * @brief Move constructor.
   * @param other The DistributionFunctions object to move from.
   */
  DistributionFunctions(DistributionFunctions &&other) noexcept;

  /**
   * @brief Move assignment operator.
   * @param other The DistributionFunctions object to move from.
   * @return Reference to this object.
   */
  DistributionFunctions &operator=(DistributionFunctions &&other) noexcept;

  /**
   * @brief Default destructor.
   */
  ~DistributionFunctions() = default;

  /**
   * @brief Deleted copy constructor (contains non-copyable std::mutex).
   */
  DistributionFunctions(const DistributionFunctions &) = delete;

  /**
   * @brief Deleted copy assignment operator (contains non-copyable std::mutex).
   */
  DistributionFunctions &operator=(const DistributionFunctions &) = delete;

  ///@}

  /** @name Accessors */
  ///@{

  /**
   * @brief Access the underlying simulation cell.
   * @return Constant reference to the Cell object.
   */
  [[nodiscard]] const correlation::core::Cell &cell() const { return *cell_; }

  /**
   * @brief Access the shared pointer to the underlying simulation cell.
   * @return Shared pointer to const Cell.
   */
  [[nodiscard]] std::shared_ptr<const correlation::core::Cell> cellPtr() const noexcept {
    return cell_;
  }

  /**
   * @brief Access a specific calculated histogram by name.
   * @param name The name of the distribution function (e.g., "g(r)", "S(Q)").
   * @return A const reference to the Histogram data.
   * @throws std::out_of_range if the name is not found.
   */
  [[nodiscard]] const Histogram &getHistogram(const std::string &name) const;

  /**
   * @brief Access a mutable calculated histogram by name.
   * @param name The name of the distribution function.
   * @return A mutable reference to the Histogram data.
   * @throws std::out_of_range if the name is not found.
   */
  [[nodiscard]] Histogram &getMutableHistogram(const std::string &name);

  /**
   * @brief Checks if a calculated histogram exists by name or alias.
   * @param name The name or alias to query.
   * @return True if present, false otherwise.
   */
  [[nodiscard]] bool hasHistogram(const std::string &name) const;

  /**
   * @brief Access all calculated histograms.
   * @return A map of histogram names to Histogram objects.
   */
  [[nodiscard]] const std::map<std::string, Histogram> &getAllHistograms() const {
    return histograms_;
  }

  /**
   * @brief Access mutable collection of all calculated histograms.
   * @return Mutable reference to map of histogram names to Histogram objects.
   */
  [[nodiscard]] std::map<std::string, Histogram> &getAllHistograms() noexcept {
    return histograms_;
  }

  /**
   * @brief Gets the Ashcroft-Langreth weights used for S(Q) partials.
   * @return A map of element pair strings to weight values.
   */
  [[nodiscard]] const std::map<std::string, real_t> &getAshcroftWeights() const {
    return ashcroft_weights_;
  }

  /**
   * @brief Manually add a histogram to the collection.
   * @param name Name of the histogram.
   * @param histogram The Histogram data to move into the collection.
   */
  void addHistogram(const std::string &name, Histogram &&histogram);

  /**
   * @brief Removes a histogram from the collection if present.
   * @param name Name of the histogram to remove.
   * @return True if the histogram existed and was removed, false otherwise.
   */
  bool removeHistogram(const std::string &name);

  /**
   * @brief Returns the structure analyzer providing neighbor information.
   * @return Pointer to the current StructureAnalyzer.
   */
  [[nodiscard]] const StructureAnalyzer *neighbors() const;

  /**
   * @brief Gets a list of names for all currently available histograms.
   * @return Vector of histogram name strings.
   */
  [[nodiscard]] std::vector<std::string> getAvailableHistograms() const;

  /**
   * @brief Gets the trajectory-wide dynamic properties.
   * @return Const reference to DynamicProperties.
   */
  [[nodiscard]] const DynamicProperties &dynamicProperties() const noexcept {
    return dynamic_properties_;
  }

  /**
   * @brief Gets mutable trajectory-wide dynamic properties.
   * @return Reference to DynamicProperties.
   */
  [[nodiscard]] DynamicProperties &dynamicProperties() noexcept { return dynamic_properties_; }

  /**
   * @brief Sets the trajectory-wide dynamic properties.
   * @param props The DynamicProperties struct.
   */
  void setDynamicProperties(const DynamicProperties &props) noexcept {
    dynamic_properties_ = props;
  }

  /**
   * @brief Gets the self-diffusion coefficient computed from Mean Squared Displacement (MSD).
   * @return The diffusion coefficient in Å²/fs.
   */
  [[nodiscard]] real_t getDiffusionCoefficientMSD() const noexcept {
    return dynamic_properties_.diffusion_coefficient_msd;
  }

  /**
   * @brief Sets the self-diffusion coefficient computed from Mean Squared Displacement (MSD).
   * @param diff_coeff The new diffusion coefficient value in Å²/fs.
   */
  void setDiffusionCoefficientMSD(real_t diff_coeff) noexcept {
    dynamic_properties_.diffusion_coefficient_msd = diff_coeff;
  }

  /**
   * @brief Gets the self-diffusion coefficient computed from Velocity Autocorrelation Function
   * (VACF).
   * @return The diffusion coefficient in Å²/fs.
   */
  [[nodiscard]] real_t getDiffusionCoefficientVACF() const noexcept {
    return dynamic_properties_.diffusion_coefficient_vacf;
  }

  /**
   * @brief Sets the self-diffusion coefficient computed from Velocity Autocorrelation Function
   * (VACF).
   * @param diff_coeff The new diffusion coefficient value in Å²/fs.
   */
  void setDiffusionCoefficientVACF(real_t diff_coeff) noexcept {
    dynamic_properties_.diffusion_coefficient_vacf = diff_coeff;
  }

  /**
   * @brief Gets the relaxation time computed from normalized VACF.
   * @return The relaxation time in fs.
   */
  [[nodiscard]] real_t getRelaxationTime() const noexcept {
    return dynamic_properties_.relaxation_time;
  }

  /**
   * @brief Sets the relaxation time computed from normalized VACF.
   * @param relax_time The new relaxation time value in fs.
   */
  void setRelaxationTime(real_t relax_time) noexcept {
    dynamic_properties_.relaxation_time = relax_time;
  }

  /**
   * @brief Gets the Deborah number.
   * @return The Deborah number.
   */
  [[nodiscard]] real_t getDeborahNumber() const noexcept {
    return dynamic_properties_.deborah_number;
  }

  /**
   * @brief Sets the Deborah number.
   * @param deborah_num The new Deborah number value.
   */
  void setDeborahNumber(real_t deborah_num) noexcept {
    dynamic_properties_.deborah_number = deborah_num;
  }

  /**
   * @brief Gets the scalar hyperuniformity diagnostics struct.
   * @return Const reference to HyperuniformityDiagnostics.
   */
  [[nodiscard]] const HyperuniformityDiagnostics &getHyperuniformityDiagnostics() const noexcept {
    return hyperuniformity_diagnostics_;
  }

  /**
   * @brief Sets the scalar hyperuniformity diagnostics struct.
   * @param diag The computed HyperuniformityDiagnostics values.
   */
  void setHyperuniformityDiagnostics(const HyperuniformityDiagnostics &diag) noexcept {
    hyperuniformity_diagnostics_ = diag;
  }

  /**
   * @brief Gets the real-space number variance scaling exponent β (σ²_N(R) ∝ R^β).
   * @return Scaling exponent β (0 if not computed).
   */
  [[nodiscard]] real_t getHyperuniformityBeta() const noexcept {
    return hyperuniformity_diagnostics_.variance_exponent_beta;
  }

  /**
   * @brief Gets the large-R asymptotic real-space hyperuniformity index χ_H(R_max).
   * @return Asymptotic χ_H value (0 if not computed).
   */
  [[nodiscard]] real_t getHyperuniformityChiH() const noexcept {
    return hyperuniformity_diagnostics_.asymptotic_chi_h;
  }

  /**
   * @brief Gets the reciprocal-space Torquato-Stillinger index H = S(0⁺) / S(q_peak).
   * @return H index (0 if not computed).
   */
  [[nodiscard]] real_t getHyperuniformityHIndex() const noexcept {
    return hyperuniformity_diagnostics_.torquato_h_index;
  }

  /**
   * @brief Gets the low-q structure factor scaling exponent α (S(q) ∝ q^α).
   * @return Scaling exponent α (0 if not computed).
   */
  [[nodiscard]] real_t getHyperuniformityAlpha() const noexcept {
    return hyperuniformity_diagnostics_.low_q_exponent_alpha;
  }

  /**
   * @brief Gets the electronic structure diagnostics extracted from LDOS/TDOS.
   * @return Const reference to ElectronicDiagnostics.
   */
  [[nodiscard]] const ElectronicDiagnostics &getElectronicDiagnostics() const noexcept {
    return electronic_diagnostics_;
  }

  /**
   * @brief Sets the electronic structure diagnostics extracted from LDOS/TDOS.
   * @param[in] diagnostics ElectronicDiagnostics payload to store.
   */
  void setElectronicDiagnostics(ElectronicDiagnostics diagnostics) noexcept {
    electronic_diagnostics_ = std::move(diagnostics);
  }

  /**
   * @brief Gets the superconducting screening diagnostics derived from Eliashberg α²F(ω).
   * @return Const reference to SuperconductingDiagnostics.
   */
  [[nodiscard]] const SuperconductingDiagnostics &getSuperconductingDiagnostics() const noexcept {
    return superconducting_diagnostics_;
  }

  /**
   * @brief Sets the superconducting screening diagnostics derived from Eliashberg α²F(ω).
   * @param[in] diagnostics SuperconductingDiagnostics payload to store.
   */
  void setSuperconductingDiagnostics(const SuperconductingDiagnostics &diagnostics) noexcept {
    superconducting_diagnostics_ = diagnostics;
  }

  ///@}

  /** @name Calculation Methods */
  ///@{

  /**
   * @brief Calculates the Coordination Number (CN) distribution.
   * Requires that neighbors have been computed.
   */
  void calculateCoordinationNumber();
  /**
   * @brief Calculates the radial distribution function g(r)
   * @param params RDF calculation parameters (r_max, r_bin_width).
   * @throws std::invalid_argument if parameters are invalid
   * @throws std::logic_error if cell volume is invalid
   */
  void calculateRDF(RDFParams params = {});

  /**
   * @brief Calculates the Plane Angle Distribution (PAD).
   * @param bin_width Width of angular bins in degrees.
   */
  void calculatePAD(real_t bin_width = 0.25);

  /**
   * @brief Calculates the Dihedral Angle Distribution (DAD).
   * @param bin_width Width of angular bins in degrees.
   */
  void calculateDAD(real_t bin_width = 0.25);

  /**
   * @brief Calculates the Velocity Autocorrelation Function (VACF).
   * @param traj The trajectory containing pre-calculated velocities.
   * @param max_correlation_frames Maximum lag frames. -1 uses default (half
   * trajectory).
   * @param start_frame Starting frame index.
   * @param end_frame Ending frame index (exclusive).
   */
  void calculateVACF(const correlation::core::Trajectory &traj,
                     MaxFrames max_correlation_frames = {-1}, StartFrame start_frame = {0},
                     EndFrame end_frame = {static_cast<size_t>(-1)});

  /**
   * @brief Calculates the Vibrational Density of States (VDOS) from the VACF.
   * Requires calculateVACF to be called first.
   * @param window_type Time-domain tapering half-window (default: Half-Hann).
   * @param zero_pad_factor Zero-padding multiplier for FFT interpolation (>= 1, default: 4).
   * @param max_freq Maximum real frequency in THz (<= 0 uses element-based recommendation).
   */
  void calculateVDOS(VDOSWindowType window_type = VDOSWindowType::Hann, size_t zero_pad_factor = 4,
                     real_t max_freq = static_cast<real_t>(-1.0));

  /**
   * @brief Calculates the XRD pattern.
   * @param params XRD calculation parameters (lambda, theta_min, theta_max, bin_width).
   */
  void calculateXRD(XRDParams params = {});

  /**
   * @brief Smooths a specific histogram.
   * @param name Name of the histogram (e.g., "g(r)").
   * @param sigma Smoothing width.
   * @param kernel The smoothing kernel type.
   */
  void smooth(const std::string &name, real_t sigma,
              correlation::math::KernelType kernel = correlation::math::KernelType::Gaussian);

  /**
   * @brief Smooths all available histograms.
   * @param sigma Smoothing width.
   * @param kernel The smoothing kernel type.
   */
  void smoothAll(real_t sigma,
                 correlation::math::KernelType kernel = correlation::math::KernelType::Gaussian);

  /**
   * @brief Uses an external StructureAnalyzer for neighborhood/bond info.
   * @param analyzer A pre-computed external analyzer instance.
   */
  void setStructureAnalyzer(const StructureAnalyzer *analyzer);

  /**
   * @brief Takes ownership of a StructureAnalyzer for neighborhood/bond info.
   * @param analyzer A pre-computed analyzer instance.
   */
  void setStructureAnalyzerOwned(std::unique_ptr<StructureAnalyzer> analyzer);

  ///@}

  /** @name Accumulation */
  ///@{

  /**
   * @brief Adds the histograms from another DistributionFunctions object to
   * this one. Used for averaging over multiple frames.
   * @param other The other DistributionFunctions object to add.
   */
  void add(const DistributionFunctions &other);

  /**
   * @brief Scales all histograms in this object by a factor.
   *        Used for normalizing averaged distributions.
   * @param factor The scaling factor.
   */
  void scale(real_t factor);

  /**
   * @brief Computes the mean distribution functions over a trajectory.
   *        Uses parallel execution to speed up calculation.
   * @param trajectory The trajectory to analyze.
   * @param analyzer A pre-configured TrajectoryAnalyzer for neighbor info.
   * @param start_frame Index of the frame to start analysis from.
   * @param settings The analysis parameters (bin widths, cutoffs, etc.).
   * @param progress_callback Optional callback to report completion progress.
   * @return A unique_ptr to the newly created and populated DistributionFunctions object.
   */
  [[nodiscard]] static std::unique_ptr<DistributionFunctions>
  computeMean(correlation::core::Trajectory &trajectory, const TrajectoryAnalyzer &analyzer,
              size_t start_frame, const AnalysisSettings &settings,
              std::function<void(float, const std::string &)> progress_callback = nullptr);

  /**
   * @brief Generates a unique string key for a pair of element types.
   * @param type1 First element ID.
   * @param type2 Second element ID.
   * @return Canonical string key (e.g. "Si-O").
   */
  [[nodiscard]] std::string getPartialKey(int type1, int type2) const;

  /**
   * @brief Generates the inverse string key for a pair of element types.
   * @param type1 First element ID.
   * @param type2 Second element ID.
   * @return Inverse string key (e.g. "O-Si").
   */
  [[nodiscard]] std::string getInversePartialKey(int type1, int type2) const;

  /**
   * @brief Accesses the per-frame distribution store (if computed).
   * @return Const shared pointer to PerFrameDistributionStore, or nullptr.
   */
  [[nodiscard]] std::shared_ptr<const PerFrameDistributionStore> getPerFrameStore() const noexcept {
    return per_frame_store_;
  }

  /**
   * @brief Accesses mutable shared pointer to the per-frame distribution store.
   * @return Mutable shared pointer to PerFrameDistributionStore, or nullptr.
   */
  [[nodiscard]] std::shared_ptr<PerFrameDistributionStore> mutablePerFrameStore() noexcept {
    return per_frame_store_;
  }

  /**
   * @brief Computes lightweight 1D [RDF, PAD, SQ, XRD] curves for a single cell frame.
   * @param[in] cell Atomic cell frame to evaluate.
   * @param[in] settings Analysis bin/cutoff parameters.
   * @param[in] bond_cutoffs Pairwise squared bond cutoffs.
   * @param[in] wanted_metrics Boolean mask indicating which [RDF, PAD, SQ, XRD] curves are needed.
   * @return Array of computed Total curves indexed by DistributionMetric.
   */
  [[nodiscard]] static PerFrameDistributionStore::FrameCurveArray computeLightweightFrameCurves(
      const correlation::core::Cell &cell, const AnalysisSettings &settings,
      const BondCutoffMatrix &bond_cutoffs,
      std::array<bool, PerFrameDistributionStore::METRIC_COUNT> wanted_metrics);

  /**
   * @brief Sets or updates the per-frame distribution store.
   * @param[in] store Shared pointer to PerFrameDistributionStore.
   */
  void setPerFrameStore(std::shared_ptr<PerFrameDistributionStore> store) noexcept {
    per_frame_store_ = std::move(store);
  }

  ///@}

private:
  static std::unique_ptr<DistributionFunctions>
  processSingleFrame(correlation::core::Trajectory &trajectory, const TrajectoryAnalyzer &analyzer,
                     size_t frame_idx, const AnalysisSettings &settings,
                     const BondCutoffMatrix &bond_cutoffs);

  static void normalizeHistograms(DistributionFunctions &dist_funcs);

  /**
   * @brief Ensures neighbors are computed for the given cutoff.
   * @param r_max Cutoff radius.
   */
  void ensureNeighborsComputed(real_t r_max);

  /**
   * @brief Calculates weights for partial distributions based on concentrations.
   */
  void calculateAshcroftWeights();

  std::shared_ptr<const correlation::core::Cell> cell_; ///< Shared immutable cell being analyzed.
  const StructureAnalyzer *neighbors_ref_{nullptr};     ///< Pointer to external neighbor info.
  std::unique_ptr<StructureAnalyzer> neighbors_owned_;  ///< Owned neighbor info.
  real_t current_cutoff_{-1.0};   ///< Last cutoff used for neighbor searching.
  BondCutoffMatrix bond_cutoffs_; ///< Cached squared bond cutoff ranges.

  std::map<std::string, Histogram> histograms_;    ///< Storage for all analysis results.
  std::map<std::string, real_t> ashcroft_weights_; ///< Scalar weights for S(Q) calculations.
  mutable std::mutex histogram_mutex_;             ///< Protects concurrent access to histograms_.

  DynamicProperties dynamic_properties_{}; ///< Trajectory-wide dynamic properties.
  HyperuniformityDiagnostics
      hyperuniformity_diagnostics_{};              ///< Scalar hyperuniformity diagnostics.
  ElectronicDiagnostics electronic_diagnostics_{}; ///< Electronic LDOS/TDOS diagnostics.
  SuperconductingDiagnostics
      superconducting_diagnostics_{}; ///< Eliashberg α²F(ω) superconducting diagnostics.
  std::shared_ptr<PerFrameDistributionStore>
      per_frame_store_; ///< Per-frame 1D distribution curves.
};

} // namespace correlation::analysis
