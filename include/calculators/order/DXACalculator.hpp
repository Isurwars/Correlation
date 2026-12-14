/**
 * @file DXACalculator.hpp
 * @brief Dislocation Extraction Algorithm (DXA) for FCC, BCC, and HCP crystals via PTM-aligned
 * elastic mapping, defect-core skeletonization, and topological Burgers circuit integration
 * (Stukowski, Bulatov & Arsenlis, MSMSE 20, 085007, 2012).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"
#include "render3d/Scene3D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace correlation::calculators {

/**
 * @enum DXACrystalStructure
 * @brief Target crystal lattice for Dislocation Extraction Analysis.
 */
enum class DXACrystalStructure : std::uint8_t {
  Auto = 0, ///< Automatically selects the majority PTM phase (FCC, BCC, or HCP).
  FCC = 1,  ///< Face-Centered Cubic lattice.
  BCC = 2,  ///< Body-Centered Cubic lattice.
  HCP = 3,  ///< Hexagonal Close-Packed lattice.
};

/**
 * @enum DislocationType
 * @brief Crystallographic Burgers-vector family classification.
 */
enum class DislocationType : std::uint8_t {
  Other = 0,             ///< Unclassified / non-standard Burgers vector.
  FCC_Perfect_110 = 1,   ///< FCC 1/2<110> perfect dislocation.
  FCC_Shockley_112 = 2,  ///< FCC 1/6<112> Shockley partial dislocation.
  FCC_StairRod_110 = 3,  ///< FCC 1/6<110> Stair-rod dislocation.
  FCC_Hirth_100 = 4,     ///< FCC 1/3<100> Hirth lock dislocation.
  FCC_Frank_111 = 5,     ///< FCC 1/3<111> Frank partial dislocation.
  BCC_Half111 = 6,       ///< BCC 1/2<111> perfect dislocation.
  BCC_100 = 7,           ///< BCC <100> junction dislocation.
  BCC_110 = 8,           ///< BCC <110> dislocation.
  HCP_Basal_a = 9,       ///< HCP 1/3<11-20> basal <a> dislocation.
  HCP_Pyramidal_ca = 10, ///< HCP 1/3<11-23> <c+a> dislocation.
  HCP_Prismatic_c = 11,  ///< HCP <0001> <c> dislocation.
};

/**
 * @struct DXAParams
 * @brief Configuration parameters for Dislocation Extraction Analysis.
 */
struct DXAParams {
  DXACrystalStructure crystal_structure{DXACrystalStructure::Auto};
  float ptm_rmsd_cutoff{0.14F}; ///< PTM RMSD threshold separating good crystal from core.
  std::size_t max_trial_circuit_size{20U}; ///< Maximum Burgers circuit hop length.
  float line_smoothing_factor{0.25F};      ///< Laplacian smoothing weight in [0, 0.5].
  std::size_t smoothing_iterations{3U};    ///< Number of periodic Laplacian smoothing passes.
  float tube_radius{0.35F}; ///< Dislocation tube radius in Angstroms for 3D rendering.
};

/**
 * @struct DislocationSegment
 * @brief Extracted dislocation line segment with exact Burgers vector and 3D polyline.
 */
struct DislocationSegment {
  std::size_t id{0U};
  DislocationType type{DislocationType::Other};
  std::array<double, 3> burgers_vector_crystal{0.0, 0.0, 0.0}; ///< Burgers vector in lattice units.
  std::array<double, 3> burgers_vector_spatial{0.0, 0.0, 0.0}; ///< Burgers vector in Angstroms.
  double length_ang{0.0};
  bool is_closed_loop{false};
  std::vector<std::array<float, 3>> points;
  std::array<float, 3> color{0.90F, 0.20F, 0.20F};
};

/**
 * @struct DislocationJunction
 * @brief Node where two or more dislocation segments meet, with Frank's rule residual check.
 */
struct DislocationJunction {
  std::array<float, 3> position{0.0F, 0.0F, 0.0F};
  std::vector<std::size_t> incident_segment_ids;
  std::array<double, 3> net_burgers_crystal{0.0, 0.0, 0.0}; ///< Sum of outward Burgers vectors.
};

/**
 * @struct DXAResult
 * @brief Complete output of Dislocation Extraction Analysis.
 */
struct DXAResult {
  DXACrystalStructure detected_structure{DXACrystalStructure::FCC};
  double lattice_constant_ang{0.0};
  double total_line_length_ang{0.0};
  double dislocation_density_m2{0.0}; ///< Total dislocation density rho = L / V in m^-2.
  std::vector<DislocationSegment> segments;
  std::vector<DislocationJunction> junctions;
  std::unordered_map<DislocationType, double> length_by_type_ang;
  std::vector<render3d::ArrowInstance> dislocation_tubes;
  std::vector<std::uint8_t> atom_defect_mask; ///< 0 = good crystal, 1 = core, 2 = stacking fault.
  std::size_t defect_atom_count{0U};
};

/**
 * @class DXACalculator
 * @brief Extracts dislocation lines, exact Burgers vectors, crystallographic classifications,
 * junctions, and 3D renderable dislocation tubes from periodic atomistic crystals.
 */
class DXACalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Dislocation Analysis (DXA)"; }
  [[nodiscard]] std::string_view getShortName() const override { return "dxa"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Dislocation Extraction Algorithm (DXA) for FCC, BCC, and HCP crystals.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Runs full DXA dislocation extraction on a periodic simulation cell.
   * @param[in] cell Periodic simulation cell.
   * @param[in] params DXA algorithm parameters.
   * @return DXAResult containing dislocation segments, Burgers vectors, density, and 3D tubes.
   */
  [[nodiscard]] static DXAResult analyze(const correlation::core::Cell &cell,
                                         DXAParams params = {});

  /**
   * @brief Runs DXA and writes "dxa.defect_mask" (UInt8) into cell.properties().
   * @param[in,out] cell Periodic simulation cell.
   * @param[in] params DXA algorithm parameters.
   * @return DXAResult containing extracted dislocation network.
   */
  static DXAResult analyzeAndWriteProperties(correlation::core::Cell &cell, DXAParams params = {});

  /**
   * @brief Classifies a crystal-frame Burgers vector into a canonical dislocation family.
   */
  [[nodiscard]] static DislocationType
  classifyBurgersVector(DXACrystalStructure structure,
                        const std::array<double, 3> &burgers_crystal) noexcept;

  /**
   * @brief Returns human-readable name for a DislocationType.
   */
  [[nodiscard]] static std::string_view typeName(DislocationType type) noexcept;

  /**
   * @brief Returns OVITO-standard RGB color in [0, 1]^3 for a DislocationType.
   */
  [[nodiscard]] static std::array<float, 3> typeColor(DislocationType type) noexcept;
};

} // namespace correlation::calculators
