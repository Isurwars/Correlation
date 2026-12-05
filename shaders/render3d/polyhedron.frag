#version 450

layout(location = 0) in vec3 in_view_normal;
layout(location = 1) in vec4 in_color;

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

layout(location = 0) out vec4 out_frag_color;

void main() {
    vec3 n = normalize(in_view_normal);
    vec3 light_dir_view = normalize((ubo.view * vec4(ubo.light_dir.xyz, 0.0)).xyz);
    float diff = abs(dot(n, light_dir_view));
    vec3 lit = (0.38 + 0.62 * diff) * in_color.rgb;
    out_frag_color = vec4(lit, in_color.a);
}
