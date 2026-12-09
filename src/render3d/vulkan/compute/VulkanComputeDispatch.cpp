/**
 * @file VulkanComputeDispatch.cpp
 * @brief GPU compute dispatch for Steinhardt order parameters, halos, and histograms.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/vulkan/VulkanCommon.hpp"
#include "render3d/vulkan/compute/VulkanComputePushConstants.hpp"
#include "render3d/vulkan/compute/VulkanComputeService.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace correlation::render3d::vulkan {

using compute_detail::computeGridDims;
using compute_detail::emitComputeBarrier;
using compute_detail::EMPTY_CELL_SENTINEL;
using compute_detail::MAX_NEIGHBORS;

using compute_detail::PushConstantsHaloApply;
using compute_detail::PushConstantsHistogram;
using compute_detail::PushConstantsSteinhardt;

bool VulkanComputeService::evaluateOrderParametersAndApplyHalos(
    VkBuffer atom_positions_buffer, VkBuffer atom_instance_buffer, uint32_t num_atoms,
    const std::array<float, 4> &box_min, const std::array<float, 4> &box_max, float cutoff,
    const GpuHaloSettings &settings, GpuHistogramOutput &out_histogram,
    std::vector<float> *out_descriptors) {
  if (!is_initialized_ || num_atoms == 0) {
    return false;
  }

  const std::array<int32_t, 4> grid_dims = computeGridDims(box_min, box_max, cutoff);
  const uint32_t total_cells = static_cast<uint32_t>(grid_dims[0]) *
                               static_cast<uint32_t>(grid_dims[1]) *
                               static_cast<uint32_t>(grid_dims[2]);

  ensureBuffers(num_atoms);
  ensureCellGridBuffers(total_cells);

  const VkCommandBufferAllocateInfo alloc_info{
      .sType = VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO,
      .pNext = nullptr,
      .commandPool = command_pool_,
      .level = VK_COMMAND_BUFFER_LEVEL_PRIMARY,
      .commandBufferCount = 1,
  };

  VkCommandBuffer cmd_buffer = VK_NULL_HANDLE;
  if (vkAllocateCommandBuffers(device_, &alloc_info, &cmd_buffer) != VK_SUCCESS) {
    return false;
  }

  const VkCommandBufferBeginInfo begin_info{
      .sType = VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO,
      .pNext = nullptr,
      .flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT,
      .pInheritanceInfo = nullptr,
  };

  vkBeginCommandBuffer(cmd_buffer, &begin_info);

  vkCmdFillBuffer(cmd_buffer, histogram_ssbo_.buffer(), 0, (100U + 2U) * sizeof(uint32_t), 0);
  vkCmdFillBuffer(cmd_buffer, cell_head_.buffer(), 0,
                  static_cast<VkDeviceSize>(total_cells) * sizeof(uint32_t), EMPTY_CELL_SENTINEL);

  const VkMemoryBarrier barrier_clear{
      .sType = VK_STRUCTURE_TYPE_MEMORY_BARRIER,
      .pNext = nullptr,
      .srcAccessMask = VK_ACCESS_TRANSFER_WRITE_BIT,
      .dstAccessMask = VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT,
  };
  vkCmdPipelineBarrier(cmd_buffer, VK_PIPELINE_STAGE_TRANSFER_BIT,
                       VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, 0, 1, &barrier_clear, 0, nullptr, 0,
                       nullptr);

  // Pass 1a: O(N) 3D Uniform Spatial Cell-List Build
  recordCellListBuildPass(cmd_buffer, atom_positions_buffer, num_atoms, box_min, box_max, grid_dims,
                          total_cells);
  emitComputeBarrier(cmd_buffer);

  // Pass 1b: O(N) 27-Cell Neighbor Grid Traversal
  recordNeighborGridPass(cmd_buffer, atom_positions_buffer, num_atoms, box_min, box_max, grid_dims,
                         cutoff, total_cells);
  emitComputeBarrier(cmd_buffer);

  // Pass 2: Steinhardt Order Parameters
  {
    VkDescriptorSetLayout layout =
        pipelines_.descriptorSetLayout(ComputeKernelType::SteinhardtOrder);
    const VkDescriptorSetAllocateInfo ds_alloc{
        .sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO,
        .pNext = nullptr,
        .descriptorPool = descriptor_pool_,
        .descriptorSetCount = 1,
        .pSetLayouts = &layout,
    };
    VkDescriptorSet descriptor_set = VK_NULL_HANDLE;
    vkAllocateDescriptorSets(device_, &ds_alloc, &descriptor_set);

    const VkDescriptorBufferInfo desc_buf0{
        .buffer = atom_positions_buffer,
        .offset = 0,
        .range = num_atoms * sizeof(float) * 4U,
    };
    const VkDescriptorBufferInfo desc_buf1{
        .buffer = neighbor_counts_.buffer(),
        .offset = 0,
        .range = num_atoms * sizeof(uint32_t),
    };
    const VkDescriptorBufferInfo desc_buf2{
        .buffer = neighbor_indices_.buffer(),
        .offset = 0,
        .range = static_cast<VkDeviceSize>(num_atoms) * MAX_NEIGHBORS * sizeof(uint32_t),
    };
    const VkDescriptorBufferInfo desc_buf3{
        .buffer = descriptor_values_.buffer(),
        .offset = 0,
        .range = static_cast<VkDeviceSize>(num_atoms) * 4U * sizeof(float),
    };
    const VkDescriptorBufferInfo desc_buf4{
        .buffer = complex_harmonics_.buffer(),
        .offset = 0,
        .range = static_cast<VkDeviceSize>(num_atoms) * 13U * 2U * sizeof(float),
    };

    const std::array<VkWriteDescriptorSet, 5> writes{
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 0,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf0,
            .pTexelBufferView = nullptr,
        },
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 1,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf1,
            .pTexelBufferView = nullptr,
        },
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 2,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf2,
            .pTexelBufferView = nullptr,
        },
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 3,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf3,
            .pTexelBufferView = nullptr,
        },
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 4,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf4,
            .pTexelBufferView = nullptr,
        },
    };
    vkUpdateDescriptorSets(device_, static_cast<uint32_t>(writes.size()), writes.data(), 0,
                           nullptr);

    vkCmdBindPipeline(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                      pipelines_.pipeline(ComputeKernelType::SteinhardtOrder));
    vkCmdBindDescriptorSets(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                            pipelines_.pipelineLayout(ComputeKernelType::SteinhardtOrder), 0, 1,
                            &descriptor_set, 0, nullptr);

    const PushConstantsSteinhardt push_constants{
        .box_min = box_min,
        .box_max = box_max,
        .max_neighbors = MAX_NEIGHBORS,
        .num_atoms = num_atoms,
        .cutoff = cutoff,
        .pad = 0,
    };

    vkCmdPushConstants(cmd_buffer, pipelines_.pipelineLayout(ComputeKernelType::SteinhardtOrder),
                       VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(push_constants), &push_constants);

    const uint32_t groups = (num_atoms + 255U) / 256U;
    vkCmdDispatch(cmd_buffer, groups, 1, 1);
  }

  emitComputeBarrier(cmd_buffer);

  // Pass 3: In-VRAM Halo Application
  {
    VkDescriptorSetLayout layout = pipelines_.descriptorSetLayout(ComputeKernelType::HaloApply);
    const VkDescriptorSetAllocateInfo ds_alloc{
        .sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO,
        .pNext = nullptr,
        .descriptorPool = descriptor_pool_,
        .descriptorSetCount = 1,
        .pSetLayouts = &layout,
    };
    VkDescriptorSet descriptor_set = VK_NULL_HANDLE;
    vkAllocateDescriptorSets(device_, &ds_alloc, &descriptor_set);

    const VkDescriptorBufferInfo desc_buf0{
        .buffer = descriptor_values_.buffer(),
        .offset = 0,
        .range = num_atoms * sizeof(float),
    };
    const VkDescriptorBufferInfo desc_buf1{
        .buffer = atom_instance_buffer,
        .offset = 0,
        .range = num_atoms * (14U * sizeof(float)),
    };

    const std::array<VkWriteDescriptorSet, 2> writes{
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 0,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf0,
            .pTexelBufferView = nullptr,
        },
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 1,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf1,
            .pTexelBufferView = nullptr,
        },
    };
    vkUpdateDescriptorSets(device_, static_cast<uint32_t>(writes.size()), writes.data(), 0,
                           nullptr);

    vkCmdBindPipeline(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                      pipelines_.pipeline(ComputeKernelType::HaloApply));
    vkCmdBindDescriptorSets(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                            pipelines_.pipelineLayout(ComputeKernelType::HaloApply), 0, 1,
                            &descriptor_set, 0, nullptr);

    const PushConstantsHaloApply push_constants{
        .active_halo_color = settings.halo_color,
        .min_threshold = settings.min_threshold,
        .max_threshold = settings.max_threshold,
        .halo_radius_ratio = settings.halo_radius_ratio,
        .halo_intensity = settings.halo_intensity,
        .dim_non_matching = settings.dim_non_matching ? 1U : 0U,
        .hide_non_matching = settings.hide_non_matching ? 1U : 0U,
        .num_atoms = num_atoms,
        .pad = 0,
    };

    vkCmdPushConstants(cmd_buffer, pipelines_.pipelineLayout(ComputeKernelType::HaloApply),
                       VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(push_constants), &push_constants);

    const uint32_t groups = (num_atoms + 255U) / 256U;
    vkCmdDispatch(cmd_buffer, groups, 1, 1);
  }

  // Pass 4: Histogram Atomic Reduction
  {
    VkDescriptorSetLayout layout =
        pipelines_.descriptorSetLayout(ComputeKernelType::HistogramReduce);
    const VkDescriptorSetAllocateInfo ds_alloc{
        .sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO,
        .pNext = nullptr,
        .descriptorPool = descriptor_pool_,
        .descriptorSetCount = 1,
        .pSetLayouts = &layout,
    };
    VkDescriptorSet descriptor_set = VK_NULL_HANDLE;
    vkAllocateDescriptorSets(device_, &ds_alloc, &descriptor_set);

    const VkDescriptorBufferInfo desc_buf0{
        .buffer = descriptor_values_.buffer(),
        .offset = 0,
        .range = num_atoms * sizeof(float),
    };
    const VkDescriptorBufferInfo desc_buf1{
        .buffer = histogram_ssbo_.buffer(),
        .offset = 0,
        .range = (100U + 2U) * sizeof(uint32_t),
    };

    const std::array<VkWriteDescriptorSet, 2> writes{
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 0,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf0,
            .pTexelBufferView = nullptr,
        },
        VkWriteDescriptorSet{
            .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
            .pNext = nullptr,
            .dstSet = descriptor_set,
            .dstBinding = 1,
            .dstArrayElement = 0,
            .descriptorCount = 1,
            .descriptorType = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
            .pImageInfo = nullptr,
            .pBufferInfo = &desc_buf1,
            .pTexelBufferView = nullptr,
        },
    };
    vkUpdateDescriptorSets(device_, static_cast<uint32_t>(writes.size()), writes.data(), 0,
                           nullptr);

    vkCmdBindPipeline(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                      pipelines_.pipeline(ComputeKernelType::HistogramReduce));
    vkCmdBindDescriptorSets(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                            pipelines_.pipelineLayout(ComputeKernelType::HistogramReduce), 0, 1,
                            &descriptor_set, 0, nullptr);

    const PushConstantsHistogram push_constants{
        .min_val = 0.0F,
        .max_val = 1.0F,
        .threshold_min = settings.min_threshold,
        .threshold_max = settings.max_threshold,
        .num_atoms = num_atoms,
    };

    vkCmdPushConstants(cmd_buffer, pipelines_.pipelineLayout(ComputeKernelType::HistogramReduce),
                       VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(push_constants), &push_constants);

    const uint32_t groups = (num_atoms + 255U) / 256U;
    vkCmdDispatch(cmd_buffer, groups, 1, 1);
  }

  const VkMemoryBarrier barrier_readback{
      .sType = VK_STRUCTURE_TYPE_MEMORY_BARRIER,
      .pNext = nullptr,
      .srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT,
      .dstAccessMask = VK_ACCESS_TRANSFER_READ_BIT,
  };
  vkCmdPipelineBarrier(cmd_buffer, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                       VK_PIPELINE_STAGE_TRANSFER_BIT, 0, 1, &barrier_readback, 0, nullptr, 0,
                       nullptr);

  const VkBufferCopy copy_region{
      .srcOffset = 0,
      .dstOffset = 0,
      .size = (100U + 2U) * sizeof(uint32_t),
  };
  vkCmdCopyBuffer(cmd_buffer, histogram_ssbo_.buffer(), histogram_readback_.buffer(), 1,
                  &copy_region);

  if (out_descriptors != nullptr) {
    const BufferAllocationDesc readback_desc{
        .size = static_cast<VkDeviceSize>(num_atoms) * sizeof(float),
        .usage = VK_BUFFER_USAGE_TRANSFER_DST_BIT,
        .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
    };
    descriptor_readback_.ensureCapacity(device_, physical_device_, readback_desc);
    const VkBufferCopy desc_copy{
        .srcOffset = 0,
        .dstOffset = 0,
        .size = static_cast<VkDeviceSize>(num_atoms) * sizeof(float),
    };
    vkCmdCopyBuffer(cmd_buffer, descriptor_values_.buffer(), descriptor_readback_.buffer(), 1,
                    &desc_copy);
  }

  vkEndCommandBuffer(cmd_buffer);

  const VkSubmitInfo submit_info{
      .sType = VK_STRUCTURE_TYPE_SUBMIT_INFO,
      .pNext = nullptr,
      .waitSemaphoreCount = 0,
      .pWaitSemaphores = nullptr,
      .pWaitDstStageMask = nullptr,
      .commandBufferCount = 1,
      .pCommandBuffers = &cmd_buffer,
      .signalSemaphoreCount = 0,
      .pSignalSemaphores = nullptr,
  };

  vkQueueSubmit(queue_, 1, &submit_info, VK_NULL_HANDLE);
  vkQueueWaitIdle(queue_);

  vkFreeCommandBuffers(device_, command_pool_, 1, &cmd_buffer);
  vkResetDescriptorPool(device_, descriptor_pool_, 0);

  const auto *readback_ptr = reinterpret_cast<const uint32_t *>(histogram_readback_.map());
  if (readback_ptr != nullptr) {
    std::memcpy(out_histogram.bins.data(), readback_ptr, 100 * sizeof(uint32_t));
    out_histogram.matching_count = readback_ptr[100];
    out_histogram.total_count = readback_ptr[101];
    histogram_readback_.unmap();
  }

  if (out_descriptors != nullptr) {
    out_descriptors->resize(num_atoms);
    const auto *desc_ptr = reinterpret_cast<const float *>(descriptor_readback_.map());
    if (desc_ptr != nullptr) {
      std::memcpy(out_descriptors->data(), desc_ptr,
                  static_cast<std::size_t>(num_atoms) * sizeof(float));
      descriptor_readback_.unmap();
    }
  }

  return true;
}

} // namespace correlation::render3d::vulkan
