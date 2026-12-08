#version 450

layout(location = 0) in vec3 in_view_pos;
layout(location = 1) in vec3 in_view_normal;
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

layout(location = 0) out vec4 out_frag_color;

void main() {
    vec3 normal = normalize(in_view_normal);
    vec3 view_dir = normalize(-in_view_pos);
    if (dot(normal, view_dir) < 0.0) {
        normal = -normal;
    }

    vec3 light_dir_view = normalize((ubo.view * vec4(ubo.light_dir.xyz, 0.0)).xyz);
    float diff = max(dot(normal, light_dir_view), 0.0);
    vec3 half_vec = normalize(light_dir_view + view_dir);
    float spec = pow(max(dot(normal, half_vec), 0.0), 32.0) * 0.28;

    vec3 lit = (0.30 + 0.65 * diff) * in_color.rgb + vec3(spec);

    if (ubo.fog_params.x > 0.5) {
        float dist = length(in_view_pos);
        float fog_span = max(ubo.fog_params.z - ubo.fog_params.y, 1e-4);
        float fog_t = clamp((dist - ubo.fog_params.y) / fog_span, 0.0, 1.0) * ubo.fog_params.w;
        lit = mix(lit, ubo.bg_color.rgb, fog_t);
    }

    out_frag_color = vec4(clamp(lit, 0.0, 1.0), in_color.a);
}
