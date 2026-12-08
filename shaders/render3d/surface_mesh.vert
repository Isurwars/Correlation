#version 450

layout(location = 0) in vec3 in_position;
layout(location = 1) in vec3 in_normal;
layout(location = 2) in vec4 in_color;

layout(binding = 0) uniform SceneUbo {
    mat4 view;
    mat4 proj;
    vec4 camera_pos;
    vec4 light_dir;
    vec2 viewport_size;
    float fov;
    float padding;
    vec4 fog_params;
    vec4 bg_color;
} ubo;

layout(location = 0) out vec3 out_view_pos;
layout(location = 1) out vec3 out_view_normal;
layout(location = 2) out vec4 out_color;

void main() {
    vec4 view_pos = ubo.view * vec4(in_position, 1.0);
    out_view_pos = view_pos.xyz;
    out_view_normal = normalize((ubo.view * vec4(in_normal, 0.0)).xyz);
    out_color = in_color;
    gl_Position = ubo.proj * view_pos;
}
