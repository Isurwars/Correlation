/**
 * @file VulkanComputePushConstants.hpp
 * @brief Push-constant layout structs and grid helpers shared across Vulkan compute passes.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vulkan/vulkan.h>

namespace correlation::render3d::vulkan::compute_detail {

inline constexpr int32_t MAX_GRID_DIM = 64;
inline constexpr uint32_t MAX_NEIGHBORS = 64;
inline constexpr uint32_t EMPTY_CELL_SENTINEL = 0xFFFFFFFFU;

struct PushConstantsCellListBuild {
  std::array<float, 4> box_min;
  std::array<float, 4> box_max;
  std::array<int32_t, 4> grid_dims;
  uint32_t num_atoms;
  uint32_t pad0;
  uint32_t pad1;
  uint32_t pad2;
};
static_assert(sizeof(PushConstantsCellListBuild) == 64);

struct PushConstantsNeighborGrid {
  std::array<float, 4> box_min;
  std::array<float, 4> box_max;
  std::array<int32_t, 4> grid_dims;
  float cutoff;
  uint32_t max_neighbors;
  uint32_t num_atoms;
  uint32_t pad;
};
static_assert(sizeof(PushConstantsNeighborGrid) == 64);

[[nodiscard]] inline std::array<int32_t, 4> computeGridDims(const std::array<float, 4> &box_min,
                                                            const std::array<float, 4> &box_max,
                                                            float cutoff) noexcept {
  const float len_x = box_max[0] - box_min[0];
  const float len_y = box_max[1] - box_min[1];
  const float len_z = box_max[2] - box_min[2];
  if (len_x <= 0.0F || len_y <= 0.0F || len_z <= 0.0F || cutoff <= 0.0F) {
    return {1, 1, 1, 0};
  }
  const auto dim = [cutoff](float length) noexcept -> int32_t {
    const auto count = static_cast<int32_t>(std::floor(length / cutoff));
    return std::clamp(count, 1, MAX_GRID_DIM);
  };
  return {dim(len_x), dim(len_y), dim(len_z), 1};
}

inline void emitComputeBarrier(VkCommandBuffer cmd_buffer) noexcept {
  const VkMemoryBarrier barrier{
      .sType = VK_STRUCTURE_TYPE_MEMORY_BARRIER,
      .pNext = nullptr,
      .srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT,
      .dstAccessMask = VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT,
  };
  vkCmdPipelineBarrier(cmd_buffer, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                       VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, 0, 1, &barrier, 0, nullptr, 0,
                       nullptr);
}

struct PushConstantsSteinhardt {
  std::array<float, 4> box_min;
  std::array<float, 4> box_max;
  uint32_t max_neighbors;
  uint32_t num_atoms;
  float cutoff;
  uint32_t pad;
};

struct PushConstantsHaloApply {
  std::array<float, 4> active_halo_color;
  float min_threshold;
  float max_threshold;
  float halo_radius_ratio;
  float halo_intensity;
  uint32_t dim_non_matching;
  uint32_t hide_non_matching;
  uint32_t num_atoms;
  uint32_t pad;
};

struct PushConstantsHistogram {
  float min_val;
  float max_val;
  float threshold_min;
  float threshold_max;
  uint32_t num_atoms;
};

} // namespace correlation::render3d::vulkan::compute_detail
