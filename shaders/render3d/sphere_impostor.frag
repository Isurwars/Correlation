#version 450

layout(location = 0) in vec2 in_corner;
layout(location = 1) in vec3 in_view_center;
layout(location = 2) in float in_radius;
layout(location = 3) in vec4 in_color;
layout(location = 4) in vec4 in_halo_color;
layout(location = 5) in vec2 in_style; // x = halo_radius_ratio, y = dim_factor

layout(binding = 0) uniform SceneUbo {
    mat4 view;
    mat4 proj;
    vec4 camera_pos;
    vec4 light_dir;
    vec2 viewport_size;
    float fov;
    float padding;
    vec4 fog_params; // x = enabled (0/1), y = start, z = end, w = strength
    vec4 bg_color;   // rgb = background / fog target color, a = clear alpha
} ubo;

layout(location = 0) out vec4 out_frag_color;

void main() {
    float dim = in_style.y;
    if (dim <= 0.0) {
        discard;
    }

    vec3 ray_target = in_view_center + vec3(in_corner, 0.0);
    vec3 ray_dir = normalize(ray_target);

    vec3 center = in_view_center;
    float r = in_radius;

    float b = dot(ray_dir, center);
    float c = dot(center, center) - r * r;
    float discriminant = b * b - c;

    if (discriminant < 0.0) {
        discard;
    }

    float t = b - sqrt(discriminant);
    vec3 hit_point = ray_dir * t;
    vec3 normal = normalize(hit_point - center);

    vec3 light_dir_view = normalize((ubo.view * vec4(ubo.light_dir.xyz, 0.0)).xyz);
    vec3 view_dir = -ray_dir;
    vec3 halfway = normalize(light_dir_view + view_dir);

    float diff = max(dot(normal, light_dir_view), 0.0);
    float lighting_mode = ubo.light_dir.w;
    float hemi = 0.5 + 0.5 * normal.y;

    float shininess = (lighting_mode >= 1.5) ? 48.0 : ((lighting_mode >= 0.5) ? 12.0 : 32.0);
    float spec = pow(max(dot(normal, halfway), 0.0), shininess);

    vec3 ambient_rgb = mix(vec3(0.22, 0.24, 0.30), vec3(0.42, 0.44, 0.48), hemi);
    float diff_weight = 0.65;
    float spec_weight = 0.30;
    float rim_weight = 0.16;

    if (lighting_mode >= 1.5) {
        // High-Contrast dramatic key light
        ambient_rgb = mix(vec3(0.11, 0.12, 0.16), vec3(0.24, 0.26, 0.30), hemi);
        diff_weight = 0.90;
        spec_weight = 0.52;
        rim_weight = 0.24;
    } else if (lighting_mode >= 0.5) {
        // Flat Publication shading for clean white-background figures
        ambient_rgb = vec3(0.58, 0.59, 0.61);
        diff_weight = 0.44;
        spec_weight = 0.06;
        rim_weight = 0.02;
    }

    float rim = pow(1.0 - max(dot(normal, view_dir), 0.0), 3.0) * rim_weight;
    vec3 shaded = (ambient_rgb + diff_weight * diff) * in_color.rgb * dim + (spec_weight * spec + rim * dim) * vec3(1.0);

    if (ubo.fog_params.x > 0.5) {
        float view_depth = -hit_point.z;
        float fog_span = max(ubo.fog_params.z - ubo.fog_params.y, 1e-3);
        float fog_t = clamp((view_depth - ubo.fog_params.y) / fog_span, 0.0, 1.0) * ubo.fog_params.w;
        shaded = mix(shaded, ubo.bg_color.rgb, fog_t);
    }

    float dist_perp = sqrt(max(dot(center, center) - b * b, 0.0));
    float alpha = in_color.a * (1.0 - smoothstep(r * 0.985, r, dist_perp));

    out_frag_color = vec4(shaded, alpha);

    vec4 clip_hit = ubo.proj * vec4(hit_point, 1.0);
    gl_FragDepth = clip_hit.z / clip_hit.w;
}
