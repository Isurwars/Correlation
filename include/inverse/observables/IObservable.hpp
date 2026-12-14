/**
 * @file IObservable.hpp
 * @brief Target curve definition and transactional observable contract for incremental RMC.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"

#include <string>
#include <string_view>
#include <vector>

namespace correlation::inverse {

/**
 * @brief 1D target distribution curve (experimental or reference partial/total).
 */
struct TargetCurve {
  std::string label;         ///< Curve identifier (e.g., "Total", "Si-O", "O-Si-O").
  std::vector<double> x;     ///< Bin centers (r in A, theta in deg, or Q in A^-1).
  std::vector<double> y;     ///< Target curve values.
  std::vector<double> sigma; ///< Per-bin uncertainty (empty or positive; empty defaults to 1.0).
  double weight{1.0};        ///< Relative chi^2 weight for this curve.
};

/**
 * @brief Abstract contract for transactional, incrementally updated RMC observables.
 */
class IObservable {
public:
  virtual ~IObservable() = default;

  [[nodiscard]] virtual std::string_view name() const noexcept = 0;

  /**
   * @brief Builds internal state from scratch for the given cell and spatial grid.
   */
  virtual void initialize(const MutableCell &cell, const CellList &grid) = 0;

  /**
   * @brief Evaluates the chi^2 change for @p move into an internal rollback buffer.
   * @return Proposed delta chi^2 (new_chi2 - current_chi2).
   */
  [[nodiscard]] virtual double proposeMove(const MutableCell &cell, const CellList &grid,
                                           const MoveProposal &move) = 0;

  /**
   * @brief Commits the buffered move delta to internal state.
   */
  virtual void commitMove() noexcept = 0;

  /**
   * @brief Discards the buffered move delta in O(1) time.
   */
  virtual void rejectMove() noexcept = 0;

  /**
   * @brief Returns the current committed chi^2 contribution of this observable.
   */
  [[nodiscard]] virtual double currentChi2() const noexcept = 0;
};

} // namespace correlation::inverse
