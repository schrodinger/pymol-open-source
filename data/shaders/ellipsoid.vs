#include webgl_header.vs

// Ellipsoid impostor vertex shader (GLSL port of ellipsoid.slang)

attribute vec4 a_vertex_radius;
attribute vec4 a_Color;
attribute float a_rightUpFlags;
attribute vec3 a_ellipsoid_axis0;
attribute vec3 a_ellipsoid_axis1;
attribute vec3 a_ellipsoid_axis2;

varying vec4 COLOR;
varying vec3 ellipsoid_center;
varying vec3 inverse_row0;
varying vec3 inverse_row1;
varying vec3 inverse_row2;
varying vec3 point;
varying vec2 bgTextureLookup;

/*
 * horizontal and vertical adjustment of the outer tangent of the bounding
 * sphere hitting the impostor quad, in model view space (see sphere.vs)
 */
vec2 outer_tangent_adjustment(vec3 center, float radius_sq) {
    vec2 xy_dist = vec2(length(center.xz), length(center.yz));
    vec2 cos_a = clamp(center.z / xy_dist, -1., 1.);
    vec2 cos_b = xy_dist / sqrt(radius_sq + (xy_dist * xy_dist));
    vec2 cos_ab = (cos_a * cos_b + sqrt(
                (1. - cos_a * cos_a) *
                (1. - cos_b * cos_b)));
    vec2 cos_ab_sq = cos_ab * cos_ab;
    vec2 tan_ab_sq = (1. - cos_ab_sq) / cos_ab_sq;
    return min(sqrt(tan_ab_sq + 1.), 10.);
}

vec3 to_eye_space(vec3 axis) {
    return (g_ModelViewMatrix * vec4(axis, 0.)).xyz;
}

void main(void)
{
    vec4 center = g_ModelViewMatrix * vec4(a_vertex_radius.xyz, 1.);

    // Columns of A map the unit sphere onto the ellipsoid in eye space
    float radius = a_vertex_radius.w;
    vec3 axis0 = radius * to_eye_space(a_ellipsoid_axis0);
    vec3 axis1 = radius * to_eye_space(a_ellipsoid_axis1);
    vec3 axis2 = radius * to_eye_space(a_ellipsoid_axis2);

    // Rows of A^-1, which stays exact under non-uniform object scaling
    float inv_det = 1. / dot(axis0, cross(axis1, axis2));
    inverse_row0 = cross(axis1, axis2) * inv_det;
    inverse_row1 = cross(axis2, axis0) * inv_det;
    inverse_row2 = cross(axis0, axis1) * inv_det;

    // Gershgorin bound on the largest eigenvalue of A^T A
    float d01 = abs(dot(axis0, axis1));
    float d02 = abs(dot(axis0, axis2));
    float d12 = abs(dot(axis1, axis2));
    float bound_radius_sq = max(dot(axis0, axis0) + d01 + d02,
        max(dot(axis1, axis1) + d01 + d12, dot(axis2, axis2) + d02 + d12));

    float right = -1. + 2.*mod(a_rightUpFlags, 2.);
    float up = -1. + 2.*floor(mod(a_rightUpFlags/2., 2.));
    vec2 corner_offset = vec2(right, up);

#ifndef ortho
    corner_offset *= outer_tangent_adjustment(center.xyz, bound_radius_sq);
#endif

    vec4 eye_space_pos = center;
    eye_space_pos.xy += sqrt(bound_radius_sq) * corner_offset;

    COLOR = a_Color;
    ellipsoid_center = center.xyz / center.w;
    point = eye_space_pos.xyz / eye_space_pos.w;

#ifndef PYMOL_WEBGL_IOS
    gl_ClipVertex = eye_space_pos;
#endif

    gl_Position = g_ProjectionMatrix * eye_space_pos;
    bgTextureLookup = (gl_Position.xy/gl_Position.w) / 2.0 + 0.5;
}
