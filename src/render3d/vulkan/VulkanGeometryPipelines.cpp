/**
 * @file VulkanGeometryPipelines.cpp
 * @brief Vulkan cylinder bond impostor and wireframe graphics pipeline creation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/vulkan/VulkanPipelineHelpers.hpp"
#include "render3d/vulkan/VulkanPipelineManager.hpp"
#include "render3d/vulkan/shaders/CylinderImpostorSpv.hpp"
#include "render3d/vulkan/shaders/LineWireframeSpv.hpp"

#include <array>
#include <cstdint>

namespace correlation::render3d::vulkan {

using pipeline_detail::createBlendAttachmentState;
using pipeline_detail::createDepthStencilState;
using pipeline_detail::createMultisampleState;
using pipeline_detail::createRasterizationState;

bool VulkanPipelineManager::createCylinderPipeline(VkRenderPass render_pass) {
  VkShaderModule vert_module = createShaderModule(shaders::getCylinderImpostorVertSpv());
  VkShaderModule frag_module = createShaderModule(shaders::getCylinderImpostorFragSpv());
  if (vert_module == VK_NULL_HANDLE || frag_module == VK_NULL_HANDLE) {
    if (vert_module != VK_NULL_HANDLE) {
      vkDestroyShaderModule(device_, vert_module, nullptr);
    }
    if (frag_module != VK_NULL_HANDLE) {
      vkDestroyShaderModule(device_, frag_module, nullptr);
    }
    return false;
  }

  const std::array<VkPipelineShaderStageCreateInfo, 2> stages{
      VkPipelineShaderStageCreateInfo{
          .sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO,
          .pNext = nullptr,
          .flags = 0,
          .stage = VK_SHADER_STAGE_VERTEX_BIT,
          .module = vert_module,
          .pName = "main",
          .pSpecializationInfo = nullptr,
      },
      VkPipelineShaderStageCreateInfo{
          .sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO,
          .pNext = nullptr,
          .flags = 0,
          .stage = VK_SHADER_STAGE_FRAGMENT_BIT,
          .module = frag_module,
          .pName = "main",
          .pSpecializationInfo = nullptr,
      },
  };

  const std::array<VkVertexInputBindingDescription, 2> bindings{
      VkVertexInputBindingDescription{
          .binding = 0,
          .stride = 8,
          .inputRate = VK_VERTEX_INPUT_RATE_VERTEX,
      },
      VkVertexInputBindingDescription{
          .binding = 1,
          .stride = 64,
          .inputRate = VK_VERTEX_INPUT_RATE_INSTANCE,
      },
  };

  const std::array<VkVertexInputAttributeDescription, 7> attributes{
      VkVertexInputAttributeDescription{
          .location = 0,
          .binding = 0,
          .format = VK_FORMAT_R32G32_SFLOAT,
          .offset = 0,
      },
      VkVertexInputAttributeDescription{
          .location = 1,
          .binding = 1,
          .format = VK_FORMAT_R32G32B32_SFLOAT,
          .offset = 0,
      },
      VkVertexInputAttributeDescription{
          .location = 2,
          .binding = 1,
          .format = VK_FORMAT_R32G32B32_SFLOAT,
          .offset = 12,
      },
      VkVertexInputAttributeDescription{
          .location = 3,
          .binding = 1,
          .format = VK_FORMAT_R32_SFLOAT,
          .offset = 24,
      },
      VkVertexInputAttributeDescription{
          .location = 4,
          .binding = 1,
          .format = VK_FORMAT_R32_SFLOAT,
          .offset = 28,
      },
      VkVertexInputAttributeDescription{
          .location = 5,
          .binding = 1,
          .format = VK_FORMAT_R32G32B32A32_SFLOAT,
          .offset = 32,
      },
      VkVertexInputAttributeDescription{
          .location = 6,
          .binding = 1,
          .format = VK_FORMAT_R32G32B32A32_SFLOAT,
          .offset = 48,
      },
  };

  const VkPipelineVertexInputStateCreateInfo vertex_input{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_VERTEX_INPUT_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .vertexBindingDescriptionCount = static_cast<uint32_t>(bindings.size()),
      .pVertexBindingDescriptions = bindings.data(),
      .vertexAttributeDescriptionCount = static_cast<uint32_t>(attributes.size()),
      .pVertexAttributeDescriptions = attributes.data(),
  };

  const VkPipelineInputAssemblyStateCreateInfo input_assembly{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_INPUT_ASSEMBLY_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .topology = VK_PRIMITIVE_TOPOLOGY_TRIANGLE_STRIP,
      .primitiveRestartEnable = VK_FALSE,
  };

  const std::array<VkDynamicState, 2> dynamic_states{
      VK_DYNAMIC_STATE_VIEWPORT,
      VK_DYNAMIC_STATE_SCISSOR,
  };
  const VkPipelineDynamicStateCreateInfo dynamic_state{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_DYNAMIC_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .dynamicStateCount = static_cast<uint32_t>(dynamic_states.size()),
      .pDynamicStates = dynamic_states.data(),
  };

  const VkPipelineViewportStateCreateInfo viewport_state{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_VIEWPORT_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .viewportCount = 1,
      .pViewports = nullptr,
      .scissorCount = 1,
      .pScissors = nullptr,
  };

  const VkPipelineRasterizationStateCreateInfo rasterization = createRasterizationState();
  const VkPipelineMultisampleStateCreateInfo multisample = createMultisampleState();
  const VkPipelineDepthStencilStateCreateInfo depth_stencil = createDepthStencilState();
  const VkPipelineColorBlendAttachmentState color_blend_attachment = createBlendAttachmentState();

  const VkPipelineColorBlendStateCreateInfo color_blend{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_COLOR_BLEND_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .logicOpEnable = VK_FALSE,
      .logicOp = VK_LOGIC_OP_COPY,
      .attachmentCount = 1,
      .pAttachments = &color_blend_attachment,
      .blendConstants = {0.0F, 0.0F, 0.0F, 0.0F},
  };

  const VkGraphicsPipelineCreateInfo pipeline_info{
      .sType = VK_STRUCTURE_TYPE_GRAPHICS_PIPELINE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .stageCount = static_cast<uint32_t>(stages.size()),
      .pStages = stages.data(),
      .pVertexInputState = &vertex_input,
      .pInputAssemblyState = &input_assembly,
      .pTessellationState = nullptr,
      .pViewportState = &viewport_state,
      .pRasterizationState = &rasterization,
      .pMultisampleState = &multisample,
      .pDepthStencilState = &depth_stencil,
      .pColorBlendState = &color_blend,
      .pDynamicState = &dynamic_state,
      .layout = pipeline_layout_,
      .renderPass = render_pass,
      .subpass = 0,
      .basePipelineHandle = VK_NULL_HANDLE,
      .basePipelineIndex = -1,
  };

  const VkResult result = vkCreateGraphicsPipelines(device_, VK_NULL_HANDLE, 1, &pipeline_info,
                                                    nullptr, &cylinder_pipeline_);

  vkDestroyShaderModule(device_, vert_module, nullptr);
  vkDestroyShaderModule(device_, frag_module, nullptr);

  return result == VK_SUCCESS;
}

bool VulkanPipelineManager::createWireframePipeline(VkRenderPass render_pass) {
  VkShaderModule vert_module = createShaderModule(shaders::getLineWireframeVertSpv());
  VkShaderModule frag_module = createShaderModule(shaders::getLineWireframeFragSpv());
  if (vert_module == VK_NULL_HANDLE || frag_module == VK_NULL_HANDLE) {
    if (vert_module != VK_NULL_HANDLE) {
      vkDestroyShaderModule(device_, vert_module, nullptr);
    }
    if (frag_module != VK_NULL_HANDLE) {
      vkDestroyShaderModule(device_, frag_module, nullptr);
    }
    return false;
  }

  const std::array<VkPipelineShaderStageCreateInfo, 2> stages{
      VkPipelineShaderStageCreateInfo{
          .sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO,
          .pNext = nullptr,
          .flags = 0,
          .stage = VK_SHADER_STAGE_VERTEX_BIT,
          .module = vert_module,
          .pName = "main",
          .pSpecializationInfo = nullptr,
      },
      VkPipelineShaderStageCreateInfo{
          .sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO,
          .pNext = nullptr,
          .flags = 0,
          .stage = VK_SHADER_STAGE_FRAGMENT_BIT,
          .module = frag_module,
          .pName = "main",
          .pSpecializationInfo = nullptr,
      },
  };

  const std::array<VkVertexInputBindingDescription, 1> bindings{
      VkVertexInputBindingDescription{
          .binding = 0,
          .stride = 28,
          .inputRate = VK_VERTEX_INPUT_RATE_VERTEX,
      },
  };

  const std::array<VkVertexInputAttributeDescription, 2> attributes{
      VkVertexInputAttributeDescription{
          .location = 0,
          .binding = 0,
          .format = VK_FORMAT_R32G32B32_SFLOAT,
          .offset = 0,
      },
      VkVertexInputAttributeDescription{
          .location = 1,
          .binding = 0,
          .format = VK_FORMAT_R32G32B32A32_SFLOAT,
          .offset = 12,
      },
  };

  const VkPipelineVertexInputStateCreateInfo vertex_input{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_VERTEX_INPUT_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .vertexBindingDescriptionCount = static_cast<uint32_t>(bindings.size()),
      .pVertexBindingDescriptions = bindings.data(),
      .vertexAttributeDescriptionCount = static_cast<uint32_t>(attributes.size()),
      .pVertexAttributeDescriptions = attributes.data(),
  };

  const VkPipelineInputAssemblyStateCreateInfo input_assembly{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_INPUT_ASSEMBLY_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .topology = VK_PRIMITIVE_TOPOLOGY_LINE_LIST,
      .primitiveRestartEnable = VK_FALSE,
  };

  const std::array<VkDynamicState, 2> dynamic_states{
      VK_DYNAMIC_STATE_VIEWPORT,
      VK_DYNAMIC_STATE_SCISSOR,
  };
  const VkPipelineDynamicStateCreateInfo dynamic_state{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_DYNAMIC_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .dynamicStateCount = static_cast<uint32_t>(dynamic_states.size()),
      .pDynamicStates = dynamic_states.data(),
  };

  const VkPipelineViewportStateCreateInfo viewport_state{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_VIEWPORT_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .viewportCount = 1,
      .pViewports = nullptr,
      .scissorCount = 1,
      .pScissors = nullptr,
  };

  const VkPipelineRasterizationStateCreateInfo rasterization = createRasterizationState();
  const VkPipelineMultisampleStateCreateInfo multisample = createMultisampleState();
  const VkPipelineDepthStencilStateCreateInfo depth_stencil = createDepthStencilState();
  const VkPipelineColorBlendAttachmentState color_blend_attachment = createBlendAttachmentState();

  const VkPipelineColorBlendStateCreateInfo color_blend{
      .sType = VK_STRUCTURE_TYPE_PIPELINE_COLOR_BLEND_STATE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .logicOpEnable = VK_FALSE,
      .logicOp = VK_LOGIC_OP_COPY,
      .attachmentCount = 1,
      .pAttachments = &color_blend_attachment,
      .blendConstants = {0.0F, 0.0F, 0.0F, 0.0F},
  };

  const VkGraphicsPipelineCreateInfo pipeline_info{
      .sType = VK_STRUCTURE_TYPE_GRAPHICS_PIPELINE_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .stageCount = static_cast<uint32_t>(stages.size()),
      .pStages = stages.data(),
      .pVertexInputState = &vertex_input,
      .pInputAssemblyState = &input_assembly,
      .pTessellationState = nullptr,
      .pViewportState = &viewport_state,
      .pRasterizationState = &rasterization,
      .pMultisampleState = &multisample,
      .pDepthStencilState = &depth_stencil,
      .pColorBlendState = &color_blend,
      .pDynamicState = &dynamic_state,
      .layout = pipeline_layout_,
      .renderPass = render_pass,
      .subpass = 0,
      .basePipelineHandle = VK_NULL_HANDLE,
      .basePipelineIndex = -1,
  };

  const VkResult result = vkCreateGraphicsPipelines(device_, VK_NULL_HANDLE, 1, &pipeline_info,
                                                    nullptr, &wireframe_pipeline_);

  vkDestroyShaderModule(device_, vert_module, nullptr);
  vkDestroyShaderModule(device_, frag_module, nullptr);

  return result == VK_SUCCESS;
}

} // namespace correlation::render3d::vulkan
