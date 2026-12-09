#version 450

// Quad corner attributes: x in [-1, 1], y in [0, 1]
layout(location = 0) in vec2 in_corner;

// Per-instance bond attributes
layout(location = 1) in vec3 in_start;
layout(location = 2) in vec3 in_end;
layout(location = 3) in float in_radius;
layout(location = 4) in float in_split_ratio;
layout(location = 5) in vec4 in_color_start;
layout(location = 6) in vec4 in_color_end;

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

layout(location = 0) out vec3 out_view_start;
layout(location = 1) out vec4 out_view_axis_len;
layout(location = 2) out vec2 out_radius_split;
layout(location = 3) out vec4 out_color_start;
layout(location = 4) out vec4 out_color_end;
layout(location = 5) out vec3 out_fragment_view_pos;
layout(location = 6) out vec3 out_light_dir_view;

void main() {
    vec3 view_a = (ubo.view * vec4(in_start, 1.0)).xyz;
    vec3 view_b = (ubo.view * vec4(in_end, 1.0)).xyz;

    vec3 axis = view_b - view_a;
    float len = length(axis);
    vec3 axis_dir = (len > 1e-4) ? (axis / len) : vec3(0.0, 1.0, 0.0);

    bool is_ortho = (ubo.proj[3][3] > 0.5);
    vec3 mid = 0.5 * (view_a + view_b);
    vec3 view_ref = is_ortho ? vec3(0.0, 0.0, -1.0) : mid;
    vec3 side_raw = cross(axis_dir, view_ref);
    float side_len = length(side_raw);
    vec3 side = (side_len > 1e-4) ? (side_raw / side_len) : vec3(1.0, 0.0, 0.0);

    float r_expand = in_radius * 1.15;
    vec3 pos_along_axis = mix(view_a - axis_dir * (r_expand * 0.25),
                              view_b + axis_dir * (r_expand * 0.25),
                              in_corner.y);
    vec3 final_view_pos = pos_along_axis + side * (in_corner.x * r_expand);

    gl_Position = ubo.proj * vec4(final_view_pos, 1.0);

    out_view_start = view_a;
    out_view_axis_len = vec4(axis_dir, len);
    out_radius_split = vec2(in_radius, in_split_ratio);
    out_color_start = in_color_start;
    out_color_end = in_color_end;
    out_fragment_view_pos = final_view_pos;
    out_light_dir_view = normalize((ubo.view * vec4(ubo.light_dir.xyz, 0.0)).xyz);
}
