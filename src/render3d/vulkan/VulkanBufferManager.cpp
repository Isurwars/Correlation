/**
 * @file VulkanBufferManager.cpp
 * @brief Implementation of VulkanBufferManager GPU allocations, instances, and UBO updates.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/vulkan/VulkanBufferManager.hpp"
#include <utility>

namespace correlation::render3d::vulkan {

#ifdef CORRELATION_USE_VULKAN

namespace {

constexpr float INV_255 = 1.0F / 255.0F;

[[nodiscard]] std::array<float, 4> toFloatRgba(const RgbaColor &color) noexcept {
  return {
      static_cast<float>(color.r) * INV_255,
      static_cast<float>(color.g) * INV_255,
      static_cast<float>(color.b) * INV_255,
      static_cast<float>(color.a) * INV_255,
  };
}

} // namespace

void VulkanBufferManager::moveFrom(VulkanBufferManager &other) noexcept {
  device_ = std::exchange(other.device_, VK_NULL_HANDLE);
  physical_device_ = std::exchange(other.physical_device_, VK_NULL_HANDLE);
  descriptor_pool_ = std::exchange(other.descriptor_pool_, VK_NULL_HANDLE);
  descriptor_set_ = std::exchange(other.descriptor_set_, VK_NULL_HANDLE);

  scene_ubo_ = std::move(other.scene_ubo_);
  sphere_quad_buffer_ = std::move(other.sphere_quad_buffer_);
  cylinder_quad_buffer_ = std::move(other.cylinder_quad_buffer_);
  atom_instance_buffer_ = std::move(other.atom_instance_buffer_);
  translucent_atom_instance_buffer_ = std::move(other.translucent_atom_instance_buffer_);
  bond_instance_buffer_ = std::move(other.bond_instance_buffer_);
  bond_line_vertex_buffer_ = std::move(other.bond_line_vertex_buffer_);
  wireframe_vertex_buffer_ = std::move(other.wireframe_vertex_buffer_);
  polyhedron_vertex_buffer_ = std::move(other.polyhedron_vertex_buffer_);
  opaque_mesh_vertex_buffer_ = std::move(other.opaque_mesh_vertex_buffer_);
  translucent_mesh_vertex_buffer_ = std::move(other.translucent_mesh_vertex_buffer_);

  atom_instance_count_ = std::exchange(other.atom_instance_count_, 0);
  translucent_atom_instance_count_ = std::exchange(other.translucent_atom_instance_count_, 0);
  bond_instance_count_ = std::exchange(other.bond_instance_count_, 0);
  bond_line_vertex_count_ = std::exchange(other.bond_line_vertex_count_, 0);
  wireframe_vertex_count_ = std::exchange(other.wireframe_vertex_count_, 0);
  polyhedron_vertex_count_ = std::exchange(other.polyhedron_vertex_count_, 0);
  opaque_mesh_vertex_count_ = std::exchange(other.opaque_mesh_vertex_count_, 0);
  translucent_mesh_vertex_count_ = std::exchange(other.translucent_mesh_vertex_count_, 0);
  has_active_halos_ = std::exchange(other.has_active_halos_, false);
}

bool VulkanBufferManager::initialize(VkDevice device, VkPhysicalDevice physical_device,
                                     VkDescriptorSetLayout ubo_layout) {
  destroy();
  device_ = device;
  physical_device_ = physical_device;

  if (!createSceneUbo()) {
    destroy();
    return false;
  }

  if (!createDescriptorPoolAndSet(ubo_layout)) {
    destroy();
    return false;
  }

  if (!createStaticQuadBuffers()) {
    destroy();
    return false;
  }

  return true;
}

void VulkanBufferManager::destroy() noexcept {
  atom_instance_count_ = 0;
  translucent_atom_instance_count_ = 0;
  bond_instance_count_ = 0;
  bond_line_vertex_count_ = 0;
  wireframe_vertex_count_ = 0;
  polyhedron_vertex_count_ = 0;
  opaque_mesh_vertex_count_ = 0;
  translucent_mesh_vertex_count_ = 0;
  has_active_halos_ = false;

  atom_instance_buffer_.destroy();
  translucent_atom_instance_buffer_.destroy();
  bond_instance_buffer_.destroy();
  bond_line_vertex_buffer_.destroy();
  wireframe_vertex_buffer_.destroy();
  polyhedron_vertex_buffer_.destroy();
  opaque_mesh_vertex_buffer_.destroy();
  translucent_mesh_vertex_buffer_.destroy();
  sphere_quad_buffer_.destroy();
  cylinder_quad_buffer_.destroy();
  scene_ubo_.destroy();

  if (device_ != VK_NULL_HANDLE) {
    if (descriptor_pool_ != VK_NULL_HANDLE) {
      vkDestroyDescriptorPool(device_, descriptor_pool_, nullptr);
      descriptor_pool_ = VK_NULL_HANDLE;
      descriptor_set_ = VK_NULL_HANDLE;
    }
    device_ = VK_NULL_HANDLE;
  }
  physical_device_ = VK_NULL_HANDLE;
}

bool VulkanBufferManager::createSceneUbo() {
  const BufferAllocationDesc ubo_desc{
      .size = sizeof(SceneUboData),
      .usage = VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
  };

  try {
    scene_ubo_.create(device_, physical_device_, ubo_desc);
  } catch (...) {
    return false;
  }
  return scene_ubo_.isValid();
}

bool VulkanBufferManager::createDescriptorPoolAndSet(VkDescriptorSetLayout ubo_layout) {
  const VkDescriptorPoolSize pool_size{
      .type = VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER,
      .descriptorCount = 1,
  };

  const VkDescriptorPoolCreateInfo pool_info{
      .sType = VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO,
      .pNext = nullptr,
      .flags = 0,
      .maxSets = 1,
      .poolSizeCount = 1,
      .pPoolSizes = &pool_size,
  };

  if (vkCreateDescriptorPool(device_, &pool_info, nullptr, &descriptor_pool_) != VK_SUCCESS) {
    return false;
  }

  const VkDescriptorSetAllocateInfo alloc_info{
      .sType = VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO,
      .pNext = nullptr,
      .descriptorPool = descriptor_pool_,
      .descriptorSetCount = 1,
      .pSetLayouts = &ubo_layout,
  };

  if (vkAllocateDescriptorSets(device_, &alloc_info, &descriptor_set_) != VK_SUCCESS) {
    return false;
  }

  const VkDescriptorBufferInfo buffer_info{
      .buffer = scene_ubo_.buffer(),
      .offset = 0,
      .range = sizeof(SceneUboData),
  };

  const VkWriteDescriptorSet descriptor_write{
      .sType = VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET,
      .pNext = nullptr,
      .dstSet = descriptor_set_,
      .dstBinding = 0,
      .dstArrayElement = 0,
      .descriptorCount = 1,
      .descriptorType = VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER,
      .pImageInfo = nullptr,
      .pBufferInfo = &buffer_info,
      .pTexelBufferView = nullptr,
  };

  vkUpdateDescriptorSets(device_, 1, &descriptor_write, 0, nullptr);
  return true;
}

bool VulkanBufferManager::createStaticQuadBuffers() {
  const std::array<float, 8> sphere_quad_vertices{
      -1.0F, -1.0F, 1.0F, -1.0F, -1.0F, 1.0F, 1.0F, 1.0F,
  };
  const std::array<float, 8> cylinder_quad_vertices{
      -1.0F, 0.0F, 1.0F, 0.0F, -1.0F, 1.0F, 1.0F, 1.0F,
  };

  const BufferAllocationDesc quad_desc{
      .size = sizeof(float) * 8,
      .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
  };

  try {
    sphere_quad_buffer_.create(device_, physical_device_, quad_desc);
    sphere_quad_buffer_.upload(std::as_bytes(std::span{sphere_quad_vertices}));

    cylinder_quad_buffer_.create(device_, physical_device_, quad_desc);
    cylinder_quad_buffer_.upload(std::as_bytes(std::span{cylinder_quad_vertices}));
  } catch (...) {
    return false;
  }

  return sphere_quad_buffer_.isValid() && cylinder_quad_buffer_.isValid();
}

void VulkanBufferManager::uploadScene(const Scene3D &scene, const Camera3D &camera,
                                      const ViewportDimensions &dimensions,
                                      const RenderStyleConfig &style) {
  const SlicePlaneConfig &slice_plane = scene.slicePlane();
  uploadUbo(camera, dimensions, style);
  uploadAtomInstances(scene.atoms(), slice_plane);
  uploadBondInstances(scene.bonds(), slice_plane);

  std::vector<LineSegment> combined = scene.unitCellLines();
  combined.insert(combined.end(), scene.guideLines().begin(), scene.guideLines().end());
  for (const auto &mesh : scene.meshes()) {
    if (!mesh.visible || !mesh.wireframe) {
      continue;
    }
    const std::size_t tri_count = mesh.indices.size() / 3U;
    for (std::size_t tri = 0U; tri < tri_count; ++tri) {
      const std::uint32_t idx0 = mesh.indices[tri * 3U];
      const std::uint32_t idx1 = mesh.indices[(tri * 3U) + 1U];
      const std::uint32_t idx2 = mesh.indices[(tri * 3U) + 2U];
      if (idx0 >= mesh.vertices.size() || idx1 >= mesh.vertices.size() ||
          idx2 >= mesh.vertices.size()) {
        continue;
      }
      const auto &vert0 = mesh.vertices[idx0];
      const auto &vert1 = mesh.vertices[idx1];
      const auto &vert2 = mesh.vertices[idx2];
      combined.push_back(
          LineSegment{.start = vert0.position, .end = vert1.position, .color = vert0.color});
      combined.push_back(
          LineSegment{.start = vert1.position, .end = vert2.position, .color = vert1.color});
      combined.push_back(
          LineSegment{.start = vert2.position, .end = vert0.position, .color = vert2.color});
    }
  }
  uploadWireframeLines(combined);
  uploadPolyhedra(scene.polyhedra(), slice_plane);
  uploadMeshesAndArrows(scene.meshes(), scene.arrows(), slice_plane);
}

void VulkanBufferManager::uploadUbo(const Camera3D &camera, const ViewportDimensions &dimensions,
                                    const RenderStyleConfig &style) {
  Matrix4<float> proj = camera.projectionMatrix();
  proj(1, 1) = -proj(1, 1);

  const math::Vector3<float> eye = camera.eyePosition();
  const float cam_dist = camera.distance();
  const float fog_start = cam_dist * 0.65F;
  const float fog_end = cam_dist * 1.95F;
  const bool use_fog = style.depth_cueing && style.background_color.a > 0;
  const SceneUboData ubo_data{
      .view = camera.viewMatrix().data(),
      .proj = proj.data(),
      .camera_pos = {eye.x(), eye.y(), eye.z(), 1.0F},
      .light_dir = {0.0F, 0.5F, 1.0F, static_cast<float>(style.lighting_preset)},
      .viewport_size =
          {
              static_cast<float>(dimensions.width),
              static_cast<float>(dimensions.height),
          },
      .fov = camera.fov(),
      .padding = 0.0F,
      .fog_params = {use_fog ? 1.0F : 0.0F, fog_start, fog_end, 0.52F},
      .bg_color = toFloatRgba(style.background_color),
  };

  const auto byte_span = std::as_bytes(std::span{&ubo_data, 1});
  scene_ubo_.upload(byte_span);
}

void VulkanBufferManager::uploadAtomInstances(const std::vector<AtomInstance> &atoms,
                                              const SlicePlaneConfig &slice_plane) {
  std::vector<AtomInstanceData> opaque_instances;
  std::vector<AtomInstanceData> translucent_instances;
  opaque_instances.reserve(atoms.size());
  has_active_halos_ = false;
  for (const auto &atom : atoms) {
    if (atom.color.a == 0U || !slice_plane.isPointVisible(atom.position)) {
      continue;
    }
    if (atom.halo_color.a > 0U) {
      has_active_halos_ = true;
    }
    const AtomInstanceData inst{
        .center = {atom.position.x(), atom.position.y(), atom.position.z()},
        .radius = atom.radius,
        .color = toFloatRgba(atom.color),
        .halo_color = toFloatRgba(atom.halo_color),
        .style = {atom.halo_radius_ratio, atom.dim_factor},
    };
    if (atom.color.a < 255U) {
      translucent_instances.push_back(inst);
    } else {
      opaque_instances.push_back(inst);
    }
  }

  atom_instance_count_ = static_cast<uint32_t>(opaque_instances.size());
  if (!opaque_instances.empty()) {
    const auto byte_span =
        std::as_bytes(std::span{opaque_instances.data(), opaque_instances.size()});
    const BufferAllocationDesc desc{
        .size = static_cast<VkDeviceSize>(byte_span.size()),
        .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT | VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
        .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
    };
    atom_instance_buffer_.ensureCapacity(device_, physical_device_, desc);
    atom_instance_buffer_.upload(byte_span);
  }

  translucent_atom_instance_count_ = static_cast<uint32_t>(translucent_instances.size());
  if (!translucent_instances.empty()) {
    const auto byte_span =
        std::as_bytes(std::span{translucent_instances.data(), translucent_instances.size()});
    const BufferAllocationDesc desc{
        .size = static_cast<VkDeviceSize>(byte_span.size()),
        .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT | VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
        .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
    };
    translucent_atom_instance_buffer_.ensureCapacity(device_, physical_device_, desc);
    translucent_atom_instance_buffer_.upload(byte_span);
  }
}

void VulkanBufferManager::uploadBondInstances(const std::vector<BondInstance> &bonds,
                                              const SlicePlaneConfig &slice_plane) {
  constexpr std::size_t K_MAX_CYLINDER_BOND_INSTANCES = 15000;
  if (bonds.size() > K_MAX_CYLINDER_BOND_INSTANCES) {
    bond_instance_count_ = 0;
    std::vector<WireframeVertexData> line_verts;
    line_verts.reserve(bonds.size() * 4U);
    for (const auto &bond : bonds) {
      const math::Vector3<float> mid_pt = (bond.start + bond.end) * 0.5F;
      if (!slice_plane.isPointVisible(mid_pt)) {
        continue;
      }
      const float split = std::clamp(bond.split_ratio, 0.0F, 1.0F);
      const math::Vector3<float> split_pt = bond.start + (bond.end - bond.start) * split;
      const auto col_a = toFloatRgba(bond.color);
      const auto col_b = toFloatRgba((bond.color_end.a > 0U) ? bond.color_end : bond.color);
      line_verts.push_back(WireframeVertexData{
          .position = {bond.start.x(), bond.start.y(), bond.start.z()},
          .color = col_a,
      });
      line_verts.push_back(WireframeVertexData{
          .position = {split_pt.x(), split_pt.y(), split_pt.z()},
          .color = col_a,
      });
      if (split < 1.0F) {
        line_verts.push_back(WireframeVertexData{
            .position = {split_pt.x(), split_pt.y(), split_pt.z()},
            .color = col_b,
        });
        line_verts.push_back(WireframeVertexData{
            .position = {bond.end.x(), bond.end.y(), bond.end.z()},
            .color = col_b,
        });
      }
    }
    bond_line_vertex_count_ = static_cast<uint32_t>(line_verts.size());
    if (line_verts.empty()) {
      return;
    }
    const auto byte_span = std::as_bytes(std::span{line_verts.data(), line_verts.size()});
    const BufferAllocationDesc desc{
        .size = static_cast<VkDeviceSize>(byte_span.size()),
        .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
        .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
    };
    bond_line_vertex_buffer_.ensureCapacity(device_, physical_device_, desc);
    bond_line_vertex_buffer_.upload(byte_span);
    return;
  }

  bond_line_vertex_count_ = 0;
  std::vector<BondInstanceData> instances;
  instances.reserve(bonds.size());
  for (const auto &bond : bonds) {
    if (!slice_plane.isPointVisible((bond.start + bond.end) * 0.5F)) {
      continue;
    }
    const RgbaColor end_col = (bond.color_end.a > 0) ? bond.color_end : bond.color;
    instances.push_back(BondInstanceData{
        .start = {bond.start.x(), bond.start.y(), bond.start.z()},
        .end = {bond.end.x(), bond.end.y(), bond.end.z()},
        .radius = bond.radius,
        .split_ratio = bond.split_ratio,
        .color_start = toFloatRgba(bond.color),
        .color_end = toFloatRgba(end_col),
    });
  }
  bond_instance_count_ = static_cast<uint32_t>(instances.size());
  if (instances.empty()) {
    return;
  }

  const auto byte_span = std::as_bytes(std::span{instances.data(), instances.size()});
  const BufferAllocationDesc desc{
      .size = static_cast<VkDeviceSize>(byte_span.size()),
      .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
  };

  bond_instance_buffer_.ensureCapacity(device_, physical_device_, desc);
  bond_instance_buffer_.upload(byte_span);
}

void VulkanBufferManager::uploadWireframeLines(const std::vector<LineSegment> &lines) {
  wireframe_vertex_count_ = static_cast<uint32_t>(lines.size() * 2);
  if (lines.empty()) {
    return;
  }

  std::vector<WireframeVertexData> vertices;
  vertices.reserve(lines.size() * 2);
  for (const auto &line : lines) {
    const std::array<float, 4> color = toFloatRgba(line.color);
    vertices.push_back(WireframeVertexData{
        .position = {line.start.x(), line.start.y(), line.start.z()},
        .color = color,
    });
    vertices.push_back(WireframeVertexData{
        .position = {line.end.x(), line.end.y(), line.end.z()},
        .color = color,
    });
  }

  const auto byte_span = std::as_bytes(std::span{vertices.data(), vertices.size()});
  const BufferAllocationDesc desc{
      .size = static_cast<VkDeviceSize>(byte_span.size()),
      .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
  };

  wireframe_vertex_buffer_.ensureCapacity(device_, physical_device_, desc);
  wireframe_vertex_buffer_.upload(byte_span);
}

void VulkanBufferManager::uploadPolyhedra(const std::vector<PolyhedronFace> &faces,
                                          const SlicePlaneConfig &slice_plane) {
  std::vector<PolyhedronVertexData> vertices;
  vertices.reserve(faces.size() * 3U);
  for (const auto &face : faces) {
    const math::Vector3<float> centroid =
        (face.vertices[0] + face.vertices[1] + face.vertices[2]) * (1.0F / 3.0F);
    if (!slice_plane.isPointVisible(centroid)) {
      continue;
    }
    const std::array<float, 4> color = toFloatRgba(face.color);
    const std::array<float, 3> normal{face.normal.x(), face.normal.y(), face.normal.z()};
    for (const auto &vert : face.vertices) {
      vertices.push_back(PolyhedronVertexData{
          .position = {vert.x(), vert.y(), vert.z()},
          .normal = normal,
          .color = color,
      });
    }
  }
  polyhedron_vertex_count_ = static_cast<uint32_t>(vertices.size());
  if (vertices.empty()) {
    return;
  }

  const auto byte_span = std::as_bytes(std::span{vertices.data(), vertices.size()});
  const BufferAllocationDesc desc{
      .size = static_cast<VkDeviceSize>(byte_span.size()),
      .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
      .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
  };

  polyhedron_vertex_buffer_.ensureCapacity(device_, physical_device_, desc);
  polyhedron_vertex_buffer_.upload(byte_span);
}

namespace {

void appendIndexedMeshVertices(const std::vector<MeshVertex> &src_verts,
                               const std::vector<std::uint32_t> &src_indices, float opacity,
                               const SlicePlaneConfig &slice_plane,
                               std::vector<PolyhedronVertexData> &dst_verts) {
  const std::size_t tri_count = src_indices.size() / 3U;
  for (std::size_t tri = 0U; tri < tri_count; ++tri) {
    const std::uint32_t idx0 = src_indices[tri * 3U];
    const std::uint32_t idx1 = src_indices[(tri * 3U) + 1U];
    const std::uint32_t idx2 = src_indices[(tri * 3U) + 2U];
    if (idx0 >= src_verts.size() || idx1 >= src_verts.size() || idx2 >= src_verts.size()) {
      continue;
    }
    const auto &vert0 = src_verts[idx0];
    const auto &vert1 = src_verts[idx1];
    const auto &vert2 = src_verts[idx2];
    const math::Vector3<float> centroid =
        (vert0.position + vert1.position + vert2.position) * (1.0F / 3.0F);
    if (!slice_plane.isPointVisible(centroid)) {
      continue;
    }
    for (const MeshVertex *vert : {&vert0, &vert1, &vert2}) {
      std::array<float, 4> rgba = toFloatRgba(vert->color);
      rgba[3] *= opacity;
      dst_verts.push_back(PolyhedronVertexData{
          .position = {vert->position.x(), vert->position.y(), vert->position.z()},
          .normal = {vert->normal.x(), vert->normal.y(), vert->normal.z()},
          .color = rgba,
      });
    }
  }
}

} // namespace

void VulkanBufferManager::uploadMeshesAndArrows(const std::vector<MeshInstance> &meshes,
                                                const std::vector<ArrowInstance> &arrows,
                                                const SlicePlaneConfig &slice_plane) {
  std::vector<PolyhedronVertexData> opaque_verts;
  std::vector<PolyhedronVertexData> translucent_verts;

  if (!arrows.empty()) {
    std::vector<MeshVertex> arrow_verts;
    std::vector<std::uint32_t> arrow_indices;
    arrow_verts.reserve(arrows.size() * 32U);
    arrow_indices.reserve(arrows.size() * 90U);
    for (const auto &arrow : arrows) {
      if (!slice_plane.isPointVisible(arrow.origin)) {
        continue;
      }
      tessellateArrowGlyph(arrow, arrow_verts, arrow_indices, 10U);
    }
    appendIndexedMeshVertices(arrow_verts, arrow_indices, 1.0F, SlicePlaneConfig{}, opaque_verts);
  }

  for (const auto &mesh : meshes) {
    if (!mesh.visible || mesh.wireframe || mesh.vertices.empty() || mesh.indices.empty()) {
      continue;
    }
    auto &target = (mesh.opacity < 0.99F) ? translucent_verts : opaque_verts;
    appendIndexedMeshVertices(mesh.vertices, mesh.indices, mesh.opacity, slice_plane, target);
  }

  opaque_mesh_vertex_count_ = static_cast<uint32_t>(opaque_verts.size());
  if (!opaque_verts.empty()) {
    const auto byte_span = std::as_bytes(std::span{opaque_verts.data(), opaque_verts.size()});
    const BufferAllocationDesc desc{
        .size = static_cast<VkDeviceSize>(byte_span.size()),
        .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
        .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
    };
    opaque_mesh_vertex_buffer_.ensureCapacity(device_, physical_device_, desc);
    opaque_mesh_vertex_buffer_.upload(byte_span);
  }

  translucent_mesh_vertex_count_ = static_cast<uint32_t>(translucent_verts.size());
  if (!translucent_verts.empty()) {
    const auto byte_span =
        std::as_bytes(std::span{translucent_verts.data(), translucent_verts.size()});
    const BufferAllocationDesc desc{
        .size = static_cast<VkDeviceSize>(byte_span.size()),
        .usage = VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
        .properties = VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT | VK_MEMORY_PROPERTY_HOST_COHERENT_BIT,
    };
    translucent_mesh_vertex_buffer_.ensureCapacity(device_, physical_device_, desc);
    translucent_mesh_vertex_buffer_.upload(byte_span);
  }
}

#endif // CORRELATION_USE_VULKAN

} // namespace correlation::render3d::vulkan
