/**
 * @file HubPlotAdapter.hpp
 * @brief Converts Calculation Hub results (DOS, Band Structure, Optical Spectra, Phonon DOS,
 *        Work Function planar average, EOS curves) into analysis::Histogram objects for unified
 *        2D plotting and SVG/PDF/PNG export via PlotController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "analysis/thermo/EquationOfStateFitter.hpp"
#include "calculators/electronic/BandStructureAnalyzer.hpp"
#include "calculators/electronic/DosAnalyzer.hpp"
#include "calculators/electronic/OpticalPropertiesCalculator.hpp"
#include "calculators/volumetric/WorkFunctionCalculator.hpp"
#include "results/CalculationResult.hpp"

#include <expected>
#include <span>
#include <string>

namespace correlation::app {

/**
 * @class HubPlotAdapter
 * @brief Stateless converter from Calculation Hub scientific results to analysis::Histogram.
 */
class HubPlotAdapter {
public:
  /**
   * @brief Adapts parsed DOSCAR/vasprun DosData into a plottable Histogram.
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromDosData(const results::DosData &dos, bool align_fermi = true);

  /**
   * @brief Adapts broadened DosAnalyzer output (total + spin + element/orbital PDOS).
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromDosResult(const calculators::electronic::DosResult &dos);

  /**
   * @brief Adapts electronic band structure dispersion curves vs k-path distance.
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromBandStructure(const calculators::electronic::BandStructureData &bands,
                    size_t max_bands = 24U);

  /**
   * @brief Adapts Kramers-Kronig optical spectra (epsilon1, epsilon2, n, k, R, EELS).
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromOpticalProperties(const calculators::electronic::OpticalPropertiesResult &opt);

  /**
   * @brief Adapts harmonic phonon density of states vs frequency (cm^-1).
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromPhononDos(const results::PhononData &phonons);

  /**
   * @brief Adapts slab work function planar & macroscopic average potential V(z).
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromWorkFunction(const calculators::volumetric::WorkFunctionResult &wf_result);

  /**
   * @brief Adapts fitted Equation-of-State E(V) curve across [v_min, v_max].
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromEosFit(const analysis::thermo::EosFitResult &fit,
             std::span<const analysis::thermo::VolumeEnergyPoint> points,
             size_t num_samples = 100U);
};

} // namespace correlation::app
