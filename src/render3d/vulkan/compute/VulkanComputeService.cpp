/**
 * @file VulkanComputeService.cpp
 * @brief VulkanComputeService initialization, SSBO management, and cell-list/neighbor passes.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/vulkan/compute/VulkanComputeService.hpp"
#include "render3d/vulkan/VulkanCommon.hpp"
#include "render3d/vulkan/compute/VulkanComputePushConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace correlation::render3d::vulkan {

using compute_detail::MAX_NEIGHBORS;

using compute_detail::PushConstantsCellListBuild;
using compute_detail::PushConstantsNeighborGrid;

void VulkanComputeService::cleanup() noexcept {
  if (device_ != VK_NULL_HANDLE) {
    if (descriptor_pool_ != VK_NULL_HANDLE) {
      vkDestroyDescriptorPool(device_, descriptor_pool_, nullptr);
      descriptor_pool_ = VK_NULL_HANDLE;
    }
    if (command_pool_ != VK_NULL_HANDLE) {
      vkDestroyCommandPool(device_, command_pool_, nullptr);
      command_pool_ = VK_NULL_HANDLE;
    }
    pipelines_.cleanup();
    cell_head_.destroy();
    atom_next_.destroy();
    neighbor_counts_.destroy();
    neighbor_indices_.destroy();
    descriptor_values_.destroy();
    complex_harmonics_.destroy();
    histogram_ssbo_.destroy();
    histogram_readback_.destroy();
    descriptor_readback_.destroy();
    host_positions_buf_.destroy();
    scratch_instances_buf_.destroy();
    device_ = VK_NULL_HANDLE;
  }
  is_initialized_ = false;
  allocated_atom_capacity_ = 0;
  allocated_cell_capacity_ = 0;
}

bool VulkanComputeService::initialize(VkDevice device, VkPhysicalDevice physical_device,
                                      VkQueue compute_queue, uint32_t queue_family_index) {
  cleanup();
  device_ = device;
  physical_device_ = physical_device;
  queue_ = compute_queue;
  queue_family_ = queue_family_index;

  if (!pipelines_.initialize(device_)) {
    cleanup();
    return false;
  }

  const VkCommandPoolCreateInfo pool_info{
      .sType = VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO,
      .pNext = nullptr,
      .flags = VK_COMMAND_POOL_CREATE_RESET_COMMAND_BUFFER_BIT,
      .queueFamilyIndex = queue_family_,
  };

  if (vkCreateCommandPool(device_, &pool_info, nullptr, &command_pool_) != VK_SUCCESS) {
    cleanup();
    return false;
  }

  const std::array<VkDescriptorPoolSize, 1> pool_sizes{
      VkDescriptorPoolSize{
          .type = VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,
          .descriptorCount = 128,
      },
  };

  const VkDescriptorPoolCreateInfo desc_pool_info{
      .sType = VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO,
      .pNext = nullptr,
      .flags = VK_DESCRIPTOR_POOL_CREATE_FREE_DESCRIPTOR_SET_BIT,
      .maxSets = 32,
      .poolSizeCount = static_cast<uint32_t>(pool_sizes.size()),
      .pPoolSizes = pool_sizes.data(),
  };

  if (vkCreateDescriptorPool(device_, &desc_pool_info, nullptr, &descriptor_pool_) != VK_SUCCESS) {
    cleanup();
    return false;
  }

  is_initialized_ = true;
  return true;
}

void VulkanComputeService::ensureBuffers(uint32_t num_atoms) {
  if (num_atoms <= allocated_atom_capacity_) {
    return;
  }
  allocated_atom_capacity_ = std::max(num_atoms * 2U, 4096U);

  const BufferAllocationDesc device_desc{
      .size = 0,
      .usage = VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT,
  };

  auto desc = device_desc;
  desc.size = allocated_atom_capacity_ * sizeof(uint32_t);
  atom_next_.ensureCapacity(device_, physical_device_, desc);
  neighbor_counts_.ensureCapacity(device_, physical_device_, desc);

  desc.size =
      static_cast<VkDeviceSize>(allocated_atom_capacity_) * MAX_NEIGHBORS * sizeof(uint32_t);
  neighbor_indices_.ensureCapacity(device_, physical_device_, desc);

  desc.size = static_cast<VkDeviceSize>(allocated_atom_capacity_) * 4U * sizeof(float);
  descriptor_values_.ensureCapacity(device_, physical_device_, desc);

  desc.size = static_cast<VkDeviceSize>(allocated_atom_capacity_) * 13U * 2U * sizeof(float);
  complex_harmonics_.ensureCapacity(device_, physical_device_, desc);

  desc.size = (100U + 2U) * sizeof(uint32_t);
  desc.usage = static_cast<VkBufferUsageFlags>(VK_BUFFER_USAGE_STORAGE_BUFFER_BIT) |
               static_cast<VkBufferUsageFlags>(VK_BUFFER_USAGE_TRANSFER_DST_BIT) |
               static_cast<VkBufferUsageFlags>(VK_BUFFER_USAGE_TRANSFER_SRC_BIT);
  histogram_ssbo_.ensureCapacity(device_, physical_device_, desc);

  desc.usage = VK_BUFFER_USAGE_TRANSFER_DST_BIT;
  desc.properties = static_cast<VkMemoryPropertyFlags>(VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT) |
                    static_cast<VkMemoryPropertyFlags>(VK_MEMORY_PROPERTY_HOST_COHERENT_BIT);
  histogram_readback_.ensureCapacity(device_, physical_device_, desc);
}

void VulkanComputeService::ensureCellGridBuffers(uint32_t total_cells) {
  if (total_cells <= allocated_cell_capacity_) {
    return;
  }
  allocated_cell_capacity_ = std::max(total_cells, 4096U);
  const BufferAllocationDesc cell_desc{
      .size = static_cast<VkDeviceSize>(allocated_cell_capacity_) * sizeof(uint32_t),
      .usage = static_cast<VkBufferUsageFlags>(VK_BUFFER_USAGE_STORAGE_BUFFER_BIT) |
               static_cast<VkBufferUsageFlags>(VK_BUFFER_USAGE_TRANSFER_DST_BIT),
      .properties = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT,
  };
  cell_head_.ensureCapacity(device_, physical_device_, cell_desc);
}

void VulkanComputeService::recordCellListBuildPass(
    VkCommandBuffer cmd_buffer, VkBuffer atom_positions_buffer, uint32_t num_atoms,
    const std::array<float, 4> &box_min, const std::array<float, 4> &box_max,
    const std::array<int32_t, 4> &grid_dims, uint32_t total_cells) {
  VkDescriptorSetLayout layout = pipelines_.descriptorSetLayout(ComputeKernelType::CellListBuild);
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
      .range = static_cast<VkDeviceSize>(num_atoms) * sizeof(float) * 4U,
  };
  const VkDescriptorBufferInfo desc_buf1{
      .buffer = cell_head_.buffer(),
      .offset = 0,
      .range = static_cast<VkDeviceSize>(total_cells) * sizeof(uint32_t),
  };
  const VkDescriptorBufferInfo desc_buf2{
      .buffer = atom_next_.buffer(),
      .offset = 0,
      .range = static_cast<VkDeviceSize>(num_atoms) * sizeof(uint32_t),
  };

  const std::array<VkWriteDescriptorSet, 3> writes{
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
  };
  vkUpdateDescriptorSets(device_, static_cast<uint32_t>(writes.size()), writes.data(), 0, nullptr);

  vkCmdBindPipeline(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                    pipelines_.pipeline(ComputeKernelType::CellListBuild));
  vkCmdBindDescriptorSets(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                          pipelines_.pipelineLayout(ComputeKernelType::CellListBuild), 0, 1,
                          &descriptor_set, 0, nullptr);

  const PushConstantsCellListBuild push_constants{
      .box_min = box_min,
      .box_max = box_max,
      .grid_dims = grid_dims,
      .num_atoms = num_atoms,
      .pad0 = 0,
      .pad1 = 0,
      .pad2 = 0,
  };
  vkCmdPushConstants(cmd_buffer, pipelines_.pipelineLayout(ComputeKernelType::CellListBuild),
                     VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(push_constants), &push_constants);

  const uint32_t groups = (num_atoms + 255U) / 256U;
  vkCmdDispatch(cmd_buffer, groups, 1, 1);
}

void VulkanComputeService::recordNeighborGridPass(
    VkCommandBuffer cmd_buffer, VkBuffer atom_positions_buffer, uint32_t num_atoms,
    const std::array<float, 4> &box_min, const std::array<float, 4> &box_max,
    const std::array<int32_t, 4> &grid_dims, float cutoff, uint32_t total_cells) {
  VkDescriptorSetLayout layout = pipelines_.descriptorSetLayout(ComputeKernelType::NeighborGrid);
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
      .range = static_cast<VkDeviceSize>(num_atoms) * sizeof(float) * 4U,
  };
  const VkDescriptorBufferInfo desc_buf1{
      .buffer = neighbor_counts_.buffer(),
      .offset = 0,
      .range = static_cast<VkDeviceSize>(num_atoms) * sizeof(uint32_t),
  };
  const VkDescriptorBufferInfo desc_buf2{
      .buffer = neighbor_indices_.buffer(),
      .offset = 0,
      .range = static_cast<VkDeviceSize>(num_atoms) * MAX_NEIGHBORS * sizeof(uint32_t),
  };
  const VkDescriptorBufferInfo desc_buf3{
      .buffer = cell_head_.buffer(),
      .offset = 0,
      .range = static_cast<VkDeviceSize>(total_cells) * sizeof(uint32_t),
  };
  const VkDescriptorBufferInfo desc_buf4{
      .buffer = atom_next_.buffer(),
      .offset = 0,
      .range = static_cast<VkDeviceSize>(num_atoms) * sizeof(uint32_t),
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
  vkUpdateDescriptorSets(device_, static_cast<uint32_t>(writes.size()), writes.data(), 0, nullptr);

  vkCmdBindPipeline(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                    pipelines_.pipeline(ComputeKernelType::NeighborGrid));
  vkCmdBindDescriptorSets(cmd_buffer, VK_PIPELINE_BIND_POINT_COMPUTE,
                          pipelines_.pipelineLayout(ComputeKernelType::NeighborGrid), 0, 1,
                          &descriptor_set, 0, nullptr);

  const PushConstantsNeighborGrid push_constants{
      .box_min = box_min,
      .box_max = box_max,
      .grid_dims = grid_dims,
      .cutoff = cutoff,
      .max_neighbors = MAX_NEIGHBORS,
      .num_atoms = num_atoms,
      .pad = 0,
  };
  vkCmdPushConstants(cmd_buffer, pipelines_.pipelineLayout(ComputeKernelType::NeighborGrid),
                     VK_SHADER_STAGE_COMPUTE_BIT, 0, sizeof(push_constants), &push_constants);

  const uint32_t groups = (num_atoms + 255U) / 256U;
  vkCmdDispatch(cmd_buffer, groups, 1, 1);
}

bool VulkanComputeService::computeDescriptorValues(
    const std::vector<std::array<float, 4>> &positions, const std::array<float, 4> &box_min,
    const std::array<float, 4> &box_max, float cutoff, app::PhaseDescriptor descriptor,
    std::vector<float> &out_values) {
  if (!is_initialized_ || positions.empty()) {
    return false;
  }
  const auto num_atoms = static_cast<uint32_t>(positions.size());
  const BufferAllocationDesc pos_desc{
      .size = static_cast<VkDeviceSize>(num_atoms) * sizeof(std::array<float, 4>),
      .usage = VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
  };
  host_positions_buf_.ensureCapacity(device_, physical_device_, pos_desc);
  host_positions_buf_.upload(std::as_bytes(std::span{positions.data(), positions.size()}));

  constexpr VkDeviceSize K_ATOM_INSTANCE_STRIDE = 56;
  const BufferAllocationDesc inst_desc{
      .size = static_cast<VkDeviceSize>(num_atoms) * K_ATOM_INSTANCE_STRIDE,
      .usage = VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT,
  };
  scratch_instances_buf_.ensureCapacity(device_, physical_device_, inst_desc);

  GpuHaloSettings settings{};
  settings.descriptor = descriptor;
  GpuHistogramOutput dummy_hist{};
  return evaluateOrderParametersAndApplyHalos(host_positions_buf_.buffer(),
                                              scratch_instances_buf_.buffer(), num_atoms, box_min,
                                              box_max, cutoff, settings, dummy_hist, &out_values);
}

} // namespace correlation::render3d::vulkan
