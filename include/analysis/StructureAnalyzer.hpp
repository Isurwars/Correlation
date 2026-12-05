/**
 * @file StructureAnalyzer.hpp
 * @brief Structural analysis utilities for neighbor detection and bond
 * topology.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/AnalysisTypes.hpp"
#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"

#include <memory>
#include <vector>

namespace correlation::analysis {

/**
 * @class StructureAnalyzer
 * @brief Computes and stores pairwise radial histograms and the CSR neighbor graph.
 *
 * Finds all atom pairs within a cutoff radius and builds the topological
 * NeighborGraph for downstream structural, angular, and dihedral calculators.
 */
class StructureAnalyzer {
public:
  /** @brief Tensor for storing raw distance histogram bins [element1][element2][bin_index]. */
  using RawHistogramTensor = std::vector<std::vector<std::vector<real_t>>>;

  /** @name Constructors & Destructors */
  ///@{
  /**
   * @brief Constructs a StructureAnalyzer using shared ownership of the Cell.
   * @param cell Shared pointer to the periodic simulation cell (zero-copy).
   * @param cutoff Neighbor search cutoff radius.
   * @param bond_cutoffs Matrix of per-pair bond cutoffs.
   * @param ignore_periodic_self_interactions Flag to ignore periodic self-interactions.
   * @param r_bin_width Bin width for radial histograms.
   */
  explicit StructureAnalyzer(std::shared_ptr<const correlation::core::Cell> cell, real_t cutoff,
                             BondCutoffMatrix bond_cutoffs,
                             bool ignore_periodic_self_interactions = true,
                             real_t r_bin_width = static_cast<real_t>(0.02));

  /**
   * @brief Constructs a StructureAnalyzer copying the cell into a shared instance.
   * @param cell Reference to the periodic simulation cell.
   * @param cutoff Neighbor search cutoff radius.
   * @param bond_cutoffs Matrix of per-pair bond cutoffs.
   * @param ignore_periodic_self_interactions Flag to ignore periodic self-interactions.
   * @param r_bin_width Bin width for radial histograms.
   */
  explicit StructureAnalyzer(const correlation::core::Cell &cell, real_t cutoff,
                             BondCutoffMatrix bond_cutoffs,
                             bool ignore_periodic_self_interactions = true,
                             real_t r_bin_width = static_cast<real_t>(0.02));

  ~StructureAnalyzer() = default;
  StructureAnalyzer(const StructureAnalyzer &) = delete;
  StructureAnalyzer &operator=(const StructureAnalyzer &) = delete;
  StructureAnalyzer(StructureAnalyzer &&other) noexcept;
  StructureAnalyzer &operator=(StructureAnalyzer &&other) noexcept;

  ///@}

  /** @name Accessors */
  ///@{
  /**
   * @brief Gets a reference to the periodic cell.
   * @return Constant reference to the Cell object.
   */
  [[nodiscard]] const correlation::core::Cell &cell() const noexcept { return *cell_; }

  /**
   * @brief Gets the shared pointer to the periodic cell.
   * @return Constant shared pointer to the Cell object.
   */
  [[nodiscard]] std::shared_ptr<const correlation::core::Cell> cellPtr() const noexcept {
    return cell_;
  }

  /**
   * @brief Gets a multi-dimensional tensor containing raw distance histogram bins.
   * @return The raw histogram tensor `[element1][element2][bin_index]`.
   */
  [[nodiscard]] const RawHistogramTensor &rawHistograms() const { return raw_histograms_; }

  /**
   * @brief Gets the corresponding neighbor graph capturing topological
   * connections.
   * @return Constant reference to the correlation::core::NeighborGraph object.
   */
  [[nodiscard]] const correlation::core::NeighborGraph &neighborGraph() const {
    return neighbor_graph_;
  }

  /**
   * @brief Returns true if periodic self-interactions are ignored.
   * @return True if periodic self-interactions are ignored.
   */
  [[nodiscard]] bool getIgnorePeriodicSelfInteractions() const {
    return ignore_periodic_self_interactions_;
  }

  ///@}

private:
  std::shared_ptr<const correlation::core::Cell> cell_; ///< Shared pointer to the periodic cell.
  real_t cutoff_sq_;                                    ///< Squared cutoff for efficiency.
  BondCutoffMatrix bond_cutoffs_;                       ///< Internal bond cutoffs matrix.

  bool ignore_periodic_self_interactions_; ///< Interaction guard.

  correlation::core::NeighborGraph neighbor_graph_; ///< Graph of topological bonds.
  RawHistogramTensor raw_histograms_;               ///< Raw distance histogram storage.
};

} // namespace correlation::analysis
