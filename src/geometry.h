#ifndef SPARSEVIEW_GEOMETRY_H
#define SPARSEVIEW_GEOMETRY_H

#include "common.h"

/* Procedural reference cage: thick spherical shell centered in the 1024^3
 * field.  Twelve circular openings pierce the shell along the face normals of
 * a regular dodecahedron.  The sparse model and the full-precision reference
 * are both derived from this single analytic definition. */

typedef struct {
    vec3_t center;
    float  r_in;
    float  r_out;
    float  hole_cos;               /* cos of opening angular radius */
    float  hole_sin;               /* sin of opening angular radius */
    vec3_t hole_axis[SV_NUM_HOLES];
    vec3_t hole_anchor_voxel[SV_NUM_HOLES]; /* original grid coord of opening */
} cage_t;

const cage_t *cage_get(void);
void          cage_init(void);

/* Material of one voxel in the 1024^3 field, analytic ground truth. */
uint8_t cage_voxel_mat(const cage_t *c, int x, int y, int z);

/* Ray / opening test against the analytic cage.
 * Returns a bit mask of holes (bit i) whose opening the ray passes through. */
uint32_t cage_ray_openings(const cage_t *c, const ray_t *r);

/* Full-precision analytic ray query: hits the exact shell surfaces rather
 * than stepping voxels.  Fills hit (mat SOLID / UNKNOWN) and openings. */
uint8_t cage_ray_query_analytic(const cage_t *c, const ray_t *r,
                                hit_t *hit, uint32_t *openings);

/* Analytic nearest material hit restricted to a t interval [t_enter,t_exit].
 * Used by octree leaves for sub-voxel precision. Returns MAT_EMPTY if the
 * interval contains no shell surface. */
uint8_t cage_ray_hit_interval(const cage_t *c, const ray_t *r,
                              float t_enter, float t_exit,
                              hit_t *hit, uint32_t *openings);

/* Primary camera ray for pixel (px,py). */
ray_t camera_ray(const camera_t *cam, int px, int py);

/* World position of an integer voxel center (continuous grid coordinates). */
vec3_t voxel_center(int x, int y, int z);

#endif
