/**
 * @file HubPlotAdapter.cpp
 * @brief Implementation of HubPlotAdapter converting Calculation Hub results to analysis::Histogram.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/formatters/HubPlotAdapter.hpp"

#include <algorithm>
#include <string>
#include <vector>

namespace correlation::app {

namespace {

[[nodiscard]] std::vector<real_t> toRealVec(std::span<const double> src, double shift = 0.0) {
  std::vector<real_t> out;
  out.reserve(src.size());
  for (const double val : src) {
    out.push_back(static_cast<real_t>(val + shift));
  }
  return out;
}

} // namespace

std::expected<analysis::Histogram, std::string>
HubPlotAdapter::fromDosData(const results::DosData &dos, bool align_fermi) {
  if (dos.energies_ev.empty() || dos.total_dos.empty()) {
    return std::unexpected("HubPlotAdapter: DosData contains no energy grid or DOS curves.");
  }
  analysis::Histogram hist{};
  hist.title = "Electronic Density of States (DOS)";
  hist.x_label = align_fermi ? "E - E_F" : "Energy";
  hist.y_label = "DOS";
  hist.x_unit = "eV";
  hist.y_unit = "states/eV";
  hist.file_suffix = "dos";
  hist.bins = toRealVec(dos.energies_ev, align_fermi ? -dos.fermi_energy_ev : 0.0);

  if (dos.total_dos.size() == 1U) {
    hist.partials["Total"] = toRealVec(dos.total_dos[0]);
  } else {
    hist.partials["Spin Up"] = toRealVec(dos.total_dos[0]);
    std::vector<real_t> down;
    down.reserve(dos.total_dos[1].size());
    for (const double val : dos.total_dos[1]) {
      down.push_back(static_cast<real_t>(-val));
    }
    hist.partials["Spin Down"] = std::move(down);
  }
  return hist;
}

std::expected<analysis::Histogram, std::string>
HubPlotAdapter::fromDosResult(const calculators::electronic::DosResult &dos) {
  if (dos.energies_ev.empty() || dos.total_dos.empty()) {
    return std::unexpected("HubPlotAdapter: DosResult is empty.");
  }
  analysis::Histogram hist{};
  hist.title = "Electronic DOS / PDOS";
  hist.x_label = "E - E_F";
  hist.y_label = "DOS";
  hist.x_unit = "eV";
  hist.y_unit = "states/eV";
  hist.file_suffix = "pdos";
  hist.bins = toRealVec(dos.energies_ev);
  hist.partials["Total"] = toRealVec(dos.total_dos);

  if (!dos.spin_up_dos.empty() && !dos.spin_down_dos.empty()) {
    hist.partials["Spin Up"] = toRealVec(dos.spin_up_dos);
    hist.partials["Spin Down"] = toRealVec(dos.spin_down_dos);
  }
  for (const auto &[elem, vals] : dos.element_pdos) {
    if (vals.size() == hist.bins.size()) {
      hist.partials["PDOS-" + elem] = toRealVec(vals);
    }
  }
  for (const auto &[orb, vals] : dos.orbital_pdos) {
    if (vals.size() == hist.bins.size()) {
      hist.partials["Orbital-" + orb] = toRealVec(vals);
    }
  }
  return hist;
}

std::expected<analysis::Histogram, std::string>
HubPlotAdapter::fromBandStructure(const calculators::electronic::BandStructureData &bands,
                                  size_t max_bands) {
  if (bands.k_distances.empty() || bands.num_bands <= 0) {
    return std::unexpected("HubPlotAdapter: BandStructureData has no k-points or bands.");
  }
  analysis::Histogram hist{};
  hist.title = "Electronic Band Structure";
  hist.x_label = "k-path";
  hist.y_label = "E - E_F";
  hist.x_unit = "A^-1";
  hist.y_unit = "eV";
  hist.file_suffix = "bands";
  hist.bins = toRealVec(bands.k_distances);

  const int band_count =
      static_cast<int>(std::min<size_t>(static_cast<size_t>(bands.num_bands), max_bands));
  for (int spin = 0; spin < bands.num_spins; ++spin) {
    std::string prefix;
    if (bands.num_spins > 1) {
      prefix = (spin == 0) ? "Up-" : "Dn-";
    }
    for (int band = 0; band < band_count; ++band) {
      std::vector<real_t> curve;
      curve.reserve(static_cast<size_t>(bands.num_kpoints));
      for (int kpt = 0; kpt < bands.num_kpoints; ++kpt) {
        curve.push_back(static_cast<real_t>(bands.energy(spin, kpt, band)));
      }
      hist.partials[prefix + "Band " + std::to_string(band + 1)] = std::move(curve);
    }
  }
  return hist;
}

std::expected<analysis::Histogram, std::string>
HubPlotAdapter::fromOpticalProperties(const calculators::electronic::OpticalPropertiesResult &opt) {
  if (opt.energies_ev.empty()) {
    return std::unexpected("HubPlotAdapter: OpticalPropertiesResult is empty.");
  }
  analysis::Histogram hist{};
  hist.title = "Optical Dielectric & Loss Spectra";
  hist.x_label = "Photon Energy";
  hist.y_label = "Optical Response";
  hist.x_unit = "eV";
  hist.y_unit = "arb.";
  hist.file_suffix = "optics";
  hist.bins = toRealVec(opt.energies_ev);

  if (opt.epsilon1.size() == hist.bins.size()) {
    hist.partials["Re(eps)"] = toRealVec(opt.epsilon1);
  }
  if (opt.epsilon2.size() == hist.bins.size()) {
    hist.partials["Im(eps)"] = toRealVec(opt.epsilon2);
  }
  if (opt.refractive_index.size() == hist.bins.size()) {
    hist.partials["n(w)"] = toRealVec(opt.refractive_index);
  }
  if (opt.extinction_k.size() == hist.bins.size()) {
    hist.partials["k(w)"] = toRealVec(opt.extinction_k);
  }
  if (opt.reflectivity.size() == hist.bins.size()) {
    hist.partials["R(w)"] = toRealVec(opt.reflectivity);
  }
  if (opt.eels_loss.size() == hist.bins.size()) {
    hist.partials["EELS"] = toRealVec(opt.eels_loss);
  }
  return hist;
}

std::expected<analysis::Histogram, std::string>
HubPlotAdapter::fromPhononDos(const results::PhononData &phonons) {
  if (phonons.dos_frequencies_cm1.empty() ||
      phonons.dos_frequencies_cm1.size() != phonons.dos_values.size()) {
    return std::unexpected("HubPlotAdapter: PhononData has no valid DOS curve.");
  }
  analysis::Histogram hist{};
  hist.title = "Phonon Density of States";
  hist.x_label = "Frequency";
  hist.y_label = "Phonon DOS";
  hist.x_unit = "cm^-1";
  hist.y_unit = "states/cm^-1";
  hist.file_suffix = "phonon_dos";
  hist.bins = toRealVec(phonons.dos_frequencies_cm1);
  hist.partials["Total"] = toRealVec(phonons.dos_values);
  return hist;
}

std::expected<analysis::Histogram, std::string>
HubPlotAdapter::fromWorkFunction(const calculators::volumetric::WorkFunctionResult &wf_result) {
  if (wf_result.planar.positions_a.empty() || wf_result.planar.planar_average.empty()) {
    return std::unexpected("HubPlotAdapter: WorkFunctionResult has no planar average profile.");
  }
  analysis::Histogram hist{};
  hist.title = "Electrostatic Potential & Work Function";
  hist.x_label = "Coordinate";
  hist.y_label = "Potential";
  hist.x_unit = "A";
  hist.y_unit = "eV";
  hist.file_suffix = "workfunction";
  hist.bins = toRealVec(wf_result.planar.positions_a);
  hist.partials["Planar Average"] = toRealVec(wf_result.planar.planar_average);
  if (wf_result.planar.macroscopic_average.size() == hist.bins.size()) {
    hist.partials["Macroscopic Average"] = toRealVec(wf_result.planar.macroscopic_average);
  }
  return hist;
}

std::expected<analysis::Histogram, std::string>
HubPlotAdapter::fromEosFit(const analysis::thermo::EosFitResult &fit,
                           std::span<const analysis::thermo::VolumeEnergyPoint> points,
                           size_t num_samples) {
  if (points.size() < 2U || num_samples < 2U) {
    return std::unexpected("HubPlotAdapter: EOS curve requires at least 2 points and samples.");
  }
  double v_min = points.front().volume_a3;
  double v_max = points.front().volume_a3;
  for (const auto &point : points) {
    v_min = std::min(v_min, point.volume_a3);
    v_max = std::max(v_max, point.volume_a3);
  }
  if (v_max <= v_min) {
    return std::unexpected("HubPlotAdapter: EOS volumes are degenerate.");
  }

  analysis::Histogram hist{};
  hist.title = "Equation of State E(V)";
  hist.x_label = "Volume";
  hist.y_label = "Total Energy";
  hist.x_unit = "A^3";
  hist.y_unit = "eV";
  hist.file_suffix = "eos";
  hist.bins.reserve(num_samples);
  std::vector<real_t> fitted;
  fitted.reserve(num_samples);

  const double vol_step = (v_max - v_min) / static_cast<double>(num_samples - 1U);
  for (size_t idx = 0U; idx < num_samples; ++idx) {
    const double vol = v_min + static_cast<double>(idx) * vol_step;
    hist.bins.push_back(static_cast<real_t>(vol));
    fitted.push_back(static_cast<real_t>(fit.evaluate(vol)));
  }
  hist.partials["EOS Fit"] = std::move(fitted);
  return hist;
}

} // namespace correlation::app
