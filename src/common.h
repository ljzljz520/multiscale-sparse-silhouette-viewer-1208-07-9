#ifndef SPARSEVIEW_COMMON_H
#define SPARSEVIEW_COMMON_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>

#define SV_GRID_N        1024
#define SV_LEAF_BITS     4
#define SV_LEAF_SIZE     (1 << SV_LEAF_BITS)          /* 16 voxels */
#define SV_TREE_DEPTH    6   /* levels 0..6; level d has 2^d nodes per axis */
#define SV_LEAF_DIM      (1 << SV_TREE_DEPTH)         /* 64 leaf bricks/axis */
#define SV_NUM_HOLES     12
#define SV_MAX_HOLES     32

#define MAT_EMPTY    0
#define MAT_SOLID    1
#define MAT_UNKNOWN  2

#define SV_PI 3.14159265358979323846

typedef struct { float x, y, z; } vec3_t;

typedef struct {
    vec3_t eye;
    vec3_t target;
    float  fov_y_deg;
    int    width;
    int    height;
} camera_t;

typedef struct {
    vec3_t origin;
    vec3_t dir;      /* normalized */
    float  tmin;
    float  tmax;
} ray_t;

typedef struct {
    uint8_t mat;      /* MAT_* */
    float   t;        /* distance along ray */
    vec3_t normal;
} hit_t;

static inline vec3_t v3(float x, float y, float z) { vec3_t r = {x, y, z}; return r; }
static inline vec3_t v3add(vec3_t a, vec3_t b) { return v3(a.x+b.x, a.y+b.y, a.z+b.z); }
static inline vec3_t v3sub(vec3_t a, vec3_t b) { return v3(a.x-b.x, a.y-b.y, a.z-b.z); }
static inline vec3_t v3scale(vec3_t a, float s) { return v3(a.x*s, a.y*s, a.z*s); }
static inline float  v3dot(vec3_t a, vec3_t b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static inline vec3_t v3cross(vec3_t a, vec3_t b) {
    return v3(a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x);
}
static inline float  v3len(vec3_t a) { return sqrtf(v3dot(a, a)); }
static inline vec3_t v3norm(vec3_t a) { float l = v3len(a); return l > 1e-12f ? v3scale(a, 1.0f/l) : a; }

static inline int64_t sv_voxel_id(int x, int y, int z) {
    return (int64_t)x + SV_GRID_N * ((int64_t)y + SV_GRID_N * (int64_t)z);
}

/* tracked allocation: bytes live are summed atomically in sv_mem_used() */
void *sv_malloc(size_t n);
void *sv_calloc(size_t n, size_t s);
void *sv_realloc(void *p, size_t old_n, size_t new_n);
void  sv_free(void *p, size_t n);
size_t sv_mem_used(void);
size_t sv_rss_bytes(void);

#endif
