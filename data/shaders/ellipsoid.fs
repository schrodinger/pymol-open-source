#ifdef PYMOL_WEBGL_IOS
#extension GL_EXT_frag_depth : require
#endif

#include webgl_header.fs

// Ellipsoid impostor fragment shader (GLSL port of ellipsoid.slang)

varying vec4 COLOR;
varying vec3 ellipsoid_center;
varying vec3 inverse_row0;
varying vec3 inverse_row1;
varying vec3 inverse_row2;
varying vec3 point;

varying vec2 bgTextureLookup;

uniform bool lighting_enabled;
uniform mat4 g_ProjectionMatrix;
uniform float g_Fog_end;
uniform float g_Fog_scale;

#include anaglyph_header.fs
#include compute_fog_color.fs
#include compute_color_for_light.fs

vec3 to_unit_sphere(vec3 v) {
    return vec3(dot(inverse_row0, v), dot(inverse_row1, v), dot(inverse_row2, v));
}

void main(void)
{
    // Starting the ray on the quad instead of at the eye keeps the unit-sphere
    // quadratic well conditioned for small, distant ellipsoids
    vec3 ray_origin = point;
#ifdef ortho
    vec3 ray_direction = vec3(0., 0., -1.);
#else
    vec3 ray_direction = normalize(point);
#endif

    vec3 local_origin = to_unit_sphere(ray_origin - ellipsoid_center);
    vec3 local_direction = to_unit_sphere(ray_direction);
    float a = dot(local_direction, local_direction);
    float half_b = dot(local_origin, local_direction);
    float c = dot(local_origin, local_origin) - 1.;
    float discriminant = half_b * half_b - a * c;
    if (discriminant < 0.0)
       discard;

    float nearest = (-half_b - sqrt(discriminant)) / a;
    vec3 ipoint = ray_origin + nearest * ray_direction;

    // The gradient of |A^-1 (p - center)|^2 is A^-T times the unit-sphere point
    vec3 unit_point = local_origin + nearest * local_direction;
    vec3 normal = normalize(unit_point.x * inverse_row0 +
                            unit_point.y * inverse_row1 +
                            unit_point.z * inverse_row2);

    vec2 clipZW = ipoint.z * g_ProjectionMatrix[2].zw +
        g_ProjectionMatrix[3].zw;
    float depth = 0.5 + 0.5 * clipZW.x / clipZW.y;

    if (depth <= 0.0 || depth >= 1.0)
      discard;

    gl_FragDepth = depth;

    if (!isPicking){
      if (lighting_enabled){
        vec4 color = ApplyColorEffects(COLOR, depth);
        color = ApplyLighting(color, normal);
        float fogv = (g_Fog_end + ipoint.z) * g_Fog_scale;
        gl_FragColor = ApplyFog(color, fogv);
      } else {
        gl_FragColor = COLOR;
      }
      PostLightingEffects(depth);
    } else {
      if (COLOR.a == 0.0) {
        // cPickableThrough
        discard;
      }
      gl_FragColor = COLOR;
    }
}
