#version 450

layout(location = 0) in vec3 in_view_start;
layout(location = 1) in vec4 in_view_axis_len;
layout(location = 2) in vec2 in_radius_split;
layout(location = 3) in vec4 in_color_start;
layout(location = 4) in vec4 in_color_end;
layout(location = 5) in vec3 in_fragment_view_pos;
layout(location = 6) in vec3 in_light_dir_view;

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
    float axis_len = in_view_axis_len.w;
    if (axis_len < 1e-4) {
        discard;
    }
    vec3 u = in_view_axis_len.xyz;

    bool is_ortho = (ubo.proj[3][3] > 0.5);
    vec3 ray_origin = is_ortho ? vec3(in_fragment_view_pos.xy, 0.0) : vec3(0.0);
    vec3 ray_dir = is_ortho ? vec3(0.0, 0.0, -1.0) : normalize(in_fragment_view_pos);

    vec3 a = in_view_start;
    vec3 m = ray_origin - a;

    vec3 d_perp = ray_dir - dot(ray_dir, u) * u;
    vec3 m_perp = m - dot(m, u) * u;

    float r = in_radius_split.x;
    float r_sq = r * r;
    float quad_a = dot(d_perp, d_perp);
    if (quad_a < 1e-6) {
        discard;
    }

    float quad_b = dot(d_perp, m_perp);
    float quad_c = dot(m_perp, m_perp) - r_sq;
    float discriminant = quad_b * quad_b - quad_a * quad_c;

    if (discriminant < 0.0) {
        discard;
    }

    float t = (-quad_b - sqrt(discriminant)) / quad_a;
    if (!is_ortho && t < 0.0) {
        discard;
    }

    vec3 hit_point = ray_origin + ray_dir * t;
    float h = dot(hit_point - a, u);

    if (h < 0.0 || h > axis_len) {
        discard;
    }

    // Sharp midpoint split (VESTA / OVITO style)
    float h_norm = h / axis_len;
    vec4 base_color = (h_norm <= in_radius_split.y) ? in_color_start : in_color_end;
    if (base_color.a <= 0.0) {
        discard;
    }

    vec3 normal = normalize((hit_point - a) - h * u);

    vec3 light_dir_view = in_light_dir_view;
    vec3 view_dir = -ray_dir;
    vec3 halfway = normalize(light_dir_view + view_dir);

    float diff = max(dot(normal, light_dir_view), 0.0);
    float lighting_mode = ubo.light_dir.w;
    float hemi = 0.5 + 0.5 * normal.y;

    float shininess = (lighting_mode >= 1.5) ? 48.0 : ((lighting_mode >= 0.5) ? 12.0 : 32.0);
    float spec = pow(max(dot(normal, halfway), 0.0), shininess);

    vec3 ambient_rgb = mix(vec3(0.22, 0.24, 0.30), vec3(0.42, 0.44, 0.48), hemi);
    float diff_weight = 0.65;
    float spec_weight = 0.26;
    float rim_weight = 0.12;

    if (lighting_mode >= 1.5) {
        ambient_rgb = mix(vec3(0.11, 0.12, 0.16), vec3(0.24, 0.26, 0.30), hemi);
        diff_weight = 0.90;
        spec_weight = 0.46;
        rim_weight = 0.20;
    } else if (lighting_mode >= 0.5) {
        ambient_rgb = vec3(0.58, 0.59, 0.61);
        diff_weight = 0.44;
        spec_weight = 0.06;
        rim_weight = 0.02;
    }

    float fresnel = 1.0 - max(dot(normal, view_dir), 0.0);
    float rim = (fresnel * fresnel * fresnel) * rim_weight;
    vec3 shaded = (ambient_rgb + diff_weight * diff) * base_color.rgb + (spec_weight * spec + rim) * vec3(1.0);

    if (ubo.fog_params.x > 0.5) {
        float view_depth = -hit_point.z;
        float fog_span = max(ubo.fog_params.z - ubo.fog_params.y, 1e-3);
        float fog_t = clamp((view_depth - ubo.fog_params.y) / fog_span, 0.0, 1.0) * ubo.fog_params.w;
        shaded = mix(shaded, ubo.bg_color.rgb, fog_t);
    }

    // Closest squared ray-to-axis distance for crisp sqrt-free silhouette anti-aliasing
    float dist_closest_sq = max(r_sq - discriminant / quad_a, 0.0);
    float alpha = base_color.a * (1.0 - smoothstep(r_sq * 0.9216, r_sq, dist_closest_sq));

    out_frag_color = vec4(shaded, alpha);

    vec4 clip_hit = ubo.proj * vec4(hit_point, 1.0);
    gl_FragDepth = clip_hit.z / clip_hit.w;
}
