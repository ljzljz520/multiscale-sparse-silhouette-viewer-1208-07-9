#include "octree.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Representation (see octree.h):
 *   node.uniform_mat == MAT_*        -> homogeneous subtree
 *   node.uniform_mat == SV_NONUNIFORM -> node.child[k] references a child
 * Leaf-level references are brick ids, inner-level references are flattened
 * node indices in the next finer level.
 */
#define BIG_T 1.0e30f

static int dim_at(int depth) { return 1 << depth; }
static inline size_t idx3(int x, int y, int z, int dim) {
    return (size_t)x + (size_t)dim * ((size_t)y + (size_t)dim * z);
}

/* ---- construction --------------------------------------------------------- */

static void analyze_leaf(const cage_t *c, int bx, int by, int bz,
                         uint8_t *uniform) {
    int x0 = bx * SV_LEAF_SIZE, y0 = by * SV_LEAF_SIZE, z0 = bz * SV_LEAF_SIZE;
    vec3_t near_c = v3sub(voxel_center(x0, y0, z0), c->center);
    vec3_t far_c  = v3sub(voxel_center(x0 + SV_LEAF_SIZE - 1,
                                       y0 + SV_LEAF_SIZE - 1,
                                       z0 + SV_LEAF_SIZE - 1), c->center);
    float pad = (float)SV_LEAF_SIZE * 0.867f;
    float nearest = v3len(near_c) - pad;
    float farthest = v3len(far_c) + pad;
    if (nearest >= c->r_out) { *uniform = MAT_EMPTY; return; }
    if (farthest < c->r_in)  { *uniform = MAT_UNKNOWN; return; }

    uint8_t first = MAT_EMPTY;
    int have = 0, mixed = 0;
    for (int z = z0; z < z0 + SV_LEAF_SIZE && !mixed; ++z)
        for (int y = y0; y < y0 + SV_LEAF_SIZE && !mixed; ++y)
            for (int x = x0; x < x0 + SV_LEAF_SIZE; ++x) {
                uint8_t m = cage_voxel_mat(c, x, y, z);
                if (!have) { have = 1; first = m; }
                else if (m != first) { mixed = 1; break; }
            }
    *uniform = mixed ? SV_NONUNIFORM : first;
}

void octree_build(octree_t *ot, const cage_t *c) {
    memset(ot, 0, sizeof(*ot));
    int dim_leaf = SV_LEAF_DIM;

    /* leaf level */
    size_t n_leaf = (size_t)dim_leaf * dim_leaf * dim_leaf;
    ot_node_t *leaves = sv_calloc(n_leaf, sizeof(ot_node_t));
    ot->level[SV_TREE_DEPTH] = leaves;
    ot->cap_bricks = 4096;
    ot->bricks = sv_malloc(sizeof(uint8_t *) * ot->cap_bricks);

    for (int bz = 0; bz < dim_leaf; ++bz)
        for (int by = 0; by < dim_leaf; ++by)
            for (int bx = 0; bx < dim_leaf; ++bx) {
                size_t idx = idx3(bx, by, bz, dim_leaf);
                uint8_t kind;
                analyze_leaf(c, bx, by, bz, &kind);
                if (kind != SV_NONUNIFORM) {
                    leaves[idx].uniform_mat = kind;
                } else {
                    if (ot->num_bricks == ot->cap_bricks) {
                        int old = ot->cap_bricks, nw = ot->cap_bricks * 2;
                        ot->bricks = sv_realloc(ot->bricks,
                            sizeof(uint8_t *) * old, sizeof(uint8_t *) * nw);
                        ot->cap_bricks = nw;
                    }
                    int bid = ot->num_bricks++;
                    uint8_t *b = sv_malloc(SV_LEAF_SIZE * SV_LEAF_SIZE * SV_LEAF_SIZE);
                    ot->bricks[bid] = b;
                    leaves[idx].uniform_mat = SV_NONUNIFORM;
                    leaves[idx].child[0] = bid;
                    int x0 = bx * SV_LEAF_SIZE, y0 = by * SV_LEAF_SIZE,
                        z0 = bz * SV_LEAF_SIZE;
                    for (int lz = 0; lz < SV_LEAF_SIZE; ++lz)
                        for (int ly = 0; ly < SV_LEAF_SIZE; ++ly)
                            for (int lx = 0; lx < SV_LEAF_SIZE; ++lx)
                                b[lx + SV_LEAF_SIZE * (ly + SV_LEAF_SIZE * lz)] =
                                    cage_voxel_mat(c, x0 + lx, y0 + ly, z0 + lz);
                }
            }

    /* inner levels bottom-up */
    for (int d = SV_TREE_DEPTH - 1; d >= 0; --d) {
        int dim = dim_at(d);
        size_t n = (size_t)dim * dim * dim;
        ot_node_t *nodes = sv_calloc(n, sizeof(ot_node_t));
        ot->level[d] = nodes;
        const ot_node_t *child_lvl = ot->level[d + 1];
        int cdim = dim * 2;
        for (int z = 0; z < dim; ++z)
            for (int y = 0; y < dim; ++y)
                for (int x = 0; x < dim; ++x) {
                    size_t idx = idx3(x, y, z, dim);
                    int uniform_mat = -1, all_uniform = 1;
                    for (int k = 0; k < 8; ++k) {
                        int cx = x * 2 + (k & 1);
                        int cy = y * 2 + ((k >> 1) & 1);
                        int cz = z * 2 + (k >> 2);
                        const ot_node_t *ch =
                            &child_lvl[idx3(cx, cy, cz, cdim)];
                        if (ch->uniform_mat == SV_NONUNIFORM) {
                            all_uniform = 0; break;
                        }
                        if (uniform_mat < 0) uniform_mat = ch->uniform_mat;
                        else if (uniform_mat != ch->uniform_mat) {
                            all_uniform = 0; break;
                        }
                    }
                    if (all_uniform) {
                        nodes[idx].uniform_mat = (uint8_t)uniform_mat;
                    } else {
                        nodes[idx].uniform_mat = SV_NONUNIFORM;
                        for (int k = 0; k < 8; ++k) {
                            int cx = x * 2 + (k & 1);
                            int cy = y * 2 + ((k >> 1) & 1);
                            int cz = z * 2 + (k >> 2);
                            nodes[idx].child[k] =
                                (int32_t)idx3(cx, cy, cz, cdim);
                        }
                    }
                }
    }

    size_t node_bytes = 0;
    for (int d = 0; d <= SV_TREE_DEPTH; ++d) {
        int dim = dim_at(d);
        node_bytes += (size_t)dim * dim * dim * sizeof(ot_node_t);
    }
    ot->node_bytes = node_bytes;
    ot->brick_bytes = (size_t)ot->num_bricks *
                      SV_LEAF_SIZE * SV_LEAF_SIZE * SV_LEAF_SIZE;
}

void octree_free(octree_t *ot) {
    for (int i = 0; i < ot->num_bricks; ++i)
        sv_free(ot->bricks[i], SV_LEAF_SIZE * SV_LEAF_SIZE * SV_LEAF_SIZE);
    sv_free(ot->bricks, sizeof(uint8_t *) * ot->cap_bricks);
    for (int d = 0; d <= SV_TREE_DEPTH; ++d) {
        int dim = dim_at(d);
        sv_free(ot->level[d], (size_t)dim * dim * dim * sizeof(ot_node_t));
    }
}

/* ---- grid DDA -------------------------------------------------------------- */

typedef struct {
    int   ix, iy, iz;
    int   sx, sy, sz;
    float tmax_x, tmax_y, tmax_z;
    float tdelta_x, tdelta_y, tdelta_z;
} dda_t;

static void dda_init(dda_t *dd, const ray_t *r, float ox, float oy, float oz,
                     float cell, float t_enter) {
    float px = r->origin.x + r->dir.x * t_enter - ox;
    float py = r->origin.y + r->dir.y * t_enter - oy;
    float pz = r->origin.z + r->dir.z * t_enter - oz;
    int cx = (int)floorf(px / cell);
    int cy = (int)floorf(py / cell);
    int cz = (int)floorf(pz / cell);
    dd->sx = (r->dir.x > 0.0f) - (r->dir.x < 0.0f);
    dd->sy = (r->dir.y > 0.0f) - (r->dir.y < 0.0f);
    dd->sz = (r->dir.z > 0.0f) - (r->dir.z < 0.0f);
    float adx = fabsf(r->dir.x), ady = fabsf(r->dir.y), adz = fabsf(r->dir.z);
    dd->tdelta_x = adx > 1e-9f ? cell / adx : BIG_T;
    dd->tdelta_y = ady > 1e-9f ? cell / ady : BIG_T;
    dd->tdelta_z = adz > 1e-9f ? cell / adz : BIG_T;
    dd->tmax_x = dd->tmax_y = dd->tmax_z = BIG_T;
    const float eps = 1e-5f;
    if (adx > 1e-9f) {
        /* distance to the next boundary in the direction of travel */
        float frac = px / cell - cx;                 /* in [0,1) */
        float span = dd->sx > 0 ? (1.0f - frac) : frac;
        dd->tmax_x = t_enter + span * cell / adx + eps;
    }
    if (ady > 1e-9f) {
        float frac = py / cell - cy;
        float span = dd->sy > 0 ? (1.0f - frac) : frac;
        dd->tmax_y = t_enter + span * cell / ady + eps;
    }
    if (adz > 1e-9f) {
        float frac = pz / cell - cz;
        float span = dd->sz > 0 ? (1.0f - frac) : frac;
        dd->tmax_z = t_enter + span * cell / adz + eps;
    }
    dd->ix = cx; dd->iy = cy; dd->iz = cz;
}

static float dda_next(dda_t *dd) {
    float t = fminf(fminf(dd->tmax_x, dd->tmax_y), dd->tmax_z);
    if (dd->tmax_x <= dd->tmax_y && dd->tmax_x <= dd->tmax_z) {
        dd->ix += dd->sx; dd->tmax_x += dd->tdelta_x;
    } else if (dd->tmax_y <= dd->tmax_z) {
        dd->iy += dd->sy; dd->tmax_y += dd->tdelta_y;
    } else {
        dd->iz += dd->sz; dd->tmax_z += dd->tdelta_z;
    }
    return t;
}

static int clip_root(const ray_t *r, float *t0, float *t1) {
    float lo = r->tmin, hi = r->tmax;
    const float *o = &r->origin.x;
    const float *d = &r->dir.x;
    for (int a = 0; a < 3; ++a) {
        if (fabsf(d[a]) < 1e-9f) {
            if (o[a] < 0.0f || o[a] > SV_GRID_N) return 0;
            continue;
        }
        float ta = (0.0f - o[a]) / d[a];
        float tb = ((float)SV_GRID_N - o[a]) / d[a];
        if (ta > tb) { float tmp = ta; ta = tb; tb = tmp; }
        if (ta > lo) lo = ta;
        if (tb < hi) hi = tb;
    }
    if (lo >= hi) return 0;
    *t0 = lo; *t1 = hi;
    return 1;
}

static vec3_t step_normal(const dda_t *dd) {
    if (dd->tmax_x <= dd->tmax_y && dd->tmax_x <= dd->tmax_z)
        return v3((float)-dd->sx, 0, 0);
    if (dd->tmax_y <= dd->tmax_z)
        return v3(0, (float)-dd->sy, 0);
    return v3(0, 0, (float)-dd->sz);
}

/* ---- sparse query ---------------------------------------------------------- */

/* Ray/AABB slab intersection in the [0,N)^3 field. Returns 0 if the ray
 * misses the box within [tlo,thi]; otherwise updates the clipped interval. */
static int ray_box(const ray_t *r, float ox, float oy, float oz, float side,
                   float tlo, float thi, float *t_enter, float *t_exit) {
    float lo = tlo, hi = thi;
    float o[3] = {r->origin.x - ox, r->origin.y - oy, r->origin.z - oz};
    float d[3] = {r->dir.x, r->dir.y, r->dir.z};
    for (int a = 0; a < 3; ++a) {
        if (fabsf(d[a]) < 1e-9f) {
            if (o[a] < 0.0f || o[a] > side) return 0;
            continue;
        }
        float ta = -o[a] / d[a];
        float tb = (side - o[a]) / d[a];
        if (ta > tb) { float tmp = ta; ta = tb; tb = tmp; }
        if (ta > lo) lo = ta;
        if (tb < hi) hi = tb;
    }
    if (lo >= hi) return 0;
    *t_enter = lo; *t_exit = hi;
    return 1;
}

/* Recursive octree traversal. depth<=6 so stack use is bounded. Each child
 * slab interval is derived from the parent interval by clipping against the
 * single splitting plane on each axis, avoiding repeated full AABB tests. */
/* Conservative test: can this node's AABB possibly intersect the outer sphere?
 * Closest point on the box to the sphere center must be within r_out. Cheap
 * enough to skip the analytic ray test for the vast majority of empty nodes. */
static int box_touches_sphere(const cage_t *c, float bx, float by, float bz,
                              float side) {
    float cx = fmaxf(bx, fminf(c->center.x, bx + side));
    float cy = fmaxf(by, fminf(c->center.y, by + side));
    float cz = fmaxf(bz, fminf(c->center.z, bz + side));
    float dx = cx - c->center.x, dy = cy - c->center.y, dz = cz - c->center.z;
    return (dx * dx + dy * dy + dz * dz) <= c->r_out * c->r_out;
}

static uint8_t trace_node(const octree_t *ot, const cage_t *c, const ray_t *r,
                          const float org[3], const float d[3],
                          const float invd[3],
                          int depth, int nx, int ny, int nz, int dim,
                          float cell, float t_enter, float t_exit,
                          hit_t *hit, uint32_t *openings) {
    const ot_node_t *node = &ot->level[depth][idx3(nx, ny, nz, dim)];

    if (node->uniform_mat != SV_NONUNIFORM) {
        /* Homogeneous EMPTY nodes far from the shell cannot hold a surface or
         * the interior region, so skip the analytic test outright. Nodes that
         * touch the outer sphere still resolve the exact material analytically
         * (needed for hole openings and sub-voxel contour precision). */
        if (node->uniform_mat == MAT_EMPTY &&
            !box_touches_sphere(c, nx * cell, ny * cell, nz * cell, cell))
            return MAT_EMPTY;
        return cage_ray_hit_interval(c, r, t_enter, t_exit, hit, openings);
    }
    if (depth == SV_TREE_DEPTH)
        return cage_ray_hit_interval(c, r, t_enter, t_exit, hit, openings);

    float half = cell * 0.5f;
    const float base[3] = {nx * cell, ny * cell, nz * cell};

    /* Traversal of the fixed 2x2x2 child grid. For each axis we only need the
     * entry half (ci) and the t at which the ray crosses this node's mid-plane
     * (tmid); a crossing behind the entry point is marked BIG_T. Reciprocals
     * make every operation a multiply/compare, with no per-node division. */
    int ci[3], step[3];
    float tmid[3];
    for (int a = 0; a < 3; ++a) {
        float da = d[a];
        float mid_world = base[a] + half;
        if (fabsf(da) < 1e-9f) {
            ci[a] = (org[a] >= mid_world) ? 1 : 0;
            step[a] = 0; tmid[a] = BIG_T;
            continue;
        }
        step[a] = da > 0.0f ? 1 : -1;
        float p = org[a] + da * t_enter;
        if (p == mid_world)
            ci[a] = da > 0.0f ? 1 : 0;     /* on the plane: take the ahead half */
        else
            ci[a] = (p > mid_world) ? 1 : 0;
        float tm = (mid_world - org[a]) * invd[a];
        /* A crossing at (or within rounding of) the entry boundary belongs to
         * the cell being entered, not the zero-width cell being left, so treat
         * it as already crossed rather than collapsing the first interval. */
        tmid[a] = (tm > t_enter + 1e-4f) ? tm : BIG_T;
    }

    float te = t_enter;
    for (;;) {
        /* child interval ends at the earliest in-node mid-plane crossing */
        float tx = t_exit;
        for (int a = 0; a < 3; ++a)
            if (tmid[a] < tx) tx = tmid[a];
        if (te < tx) {
            uint8_t m = trace_node(ot, c, r, org, d, invd, depth + 1,
                                   nx * 2 + ci[0], ny * 2 + ci[1],
                                   nz * 2 + ci[2], dim * 2, half,
                                   te, tx, hit, openings);
            if (m != MAT_EMPTY) return m;
        }
        /* cross the nearest pending mid-plane into the sibling half */
        int axis = -1;
        float best = t_exit;
        for (int a = 0; a < 3; ++a)
            if (tmid[a] < best) { best = tmid[a]; axis = a; }
        if (axis < 0) return MAT_EMPTY;
        te = best;
        ci[axis] += step[axis];
        if (ci[axis] < 0 || ci[axis] > 1) return MAT_EMPTY;
        tmid[axis] = BIG_T;     /* only one crossing per axis in a 2-grid */
    }
}

uint8_t octree_query(const octree_t *ot, const cage_t *c, const ray_t *r,
                     hit_t *hit, uint32_t *openings) {
    if (openings) *openings = 0;
    float t_enter, t_exit;
    if (!ray_box(r, 0, 0, 0, (float)SV_GRID_N, r->tmin, r->tmax,
                 &t_enter, &t_exit)) {
        if (hit) hit->mat = MAT_EMPTY;
        return MAT_EMPTY;
    }
    const float org[3] = {r->origin.x, r->origin.y, r->origin.z};
    const float d[3] = {r->dir.x, r->dir.y, r->dir.z};
    float invd[3];
    for (int a = 0; a < 3; ++a)
        invd[a] = fabsf(d[a]) < 1e-9f ? BIG_T : 1.0f / d[a];
    uint8_t m = trace_node(ot, c, r, org, d, invd, 0, 0, 0, 0, 1,
                           (float)SV_GRID_N, t_enter, t_exit, hit, openings);
    if (hit && m == MAT_EMPTY) hit->mat = MAT_EMPTY;
    if (openings) *openings |= cage_ray_openings(c, r);
    return m;
}

/* ---- full-precision dense reference ---------------------------------------- */

uint8_t dense_query(const cage_t *c, const ray_t *r,
                    hit_t *hit, uint32_t *openings) {
    if (openings) *openings = cage_ray_openings(c, r);
    float t_enter, t_exit;
    if (!clip_root(r, &t_enter, &t_exit)) {
        if (hit) hit->mat = MAT_EMPTY;
        return MAT_EMPTY;
    }
    dda_t dd;
    dda_init(&dd, r, 0, 0, 0, 1.0f, t_enter);
    int n = SV_GRID_N;
    while (dd.ix >= 0 && dd.ix < n && dd.iy >= 0 && dd.iy < n &&
           dd.iz >= 0 && dd.iz < n) {
        uint8_t m = cage_voxel_mat(c, dd.ix, dd.iy, dd.iz);
        if (m != MAT_EMPTY) {
            if (hit) { hit->mat = m; hit->t = t_enter; hit->normal = step_normal(&dd); }
            return m;
        }
        float tn = dda_next(&dd);
        t_enter = tn;
        if (tn >= t_exit) break;
    }
    if (hit) hit->mat = MAT_EMPTY;
    return MAT_EMPTY;
}
