#include "geometry.h"

static cage_t g_cage;

vec3_t voxel_center(int x, int y, int z) {
    return v3(x + 0.5f, y + 0.5f, z + 0.5f);
}

void cage_init(void) {
    cage_t *c = &g_cage;
    c->center = v3(SV_GRID_N * 0.5f, SV_GRID_N * 0.5f, SV_GRID_N * 0.5f);
    c->r_in  = 300.0f;
    c->r_out = 360.0f;
    const float hole_half_angle_deg = 7.5f;
    float ang = hole_half_angle_deg * (float)SV_PI / 180.0f;
    c->hole_cos = cosf(ang);
    c->hole_sin = sinf(ang);

    /* Face normals of a regular dodecahedron = vertices of an icosahedron. */
    const float phi = (1.0f + sqrtf(5.0f)) * 0.5f;
    vec3_t raw[12] = {
        { 0,  1,  phi}, { 0,  1, -phi}, { 0, -1,  phi}, { 0, -1, -phi},
        { 1,  phi, 0}, { 1, -phi, 0}, {-1,  phi, 0}, {-1, -phi, 0},
        { phi, 0,  1}, {-phi, 0,  1}, { phi, 0, -1}, {-phi, 0, -1}
    };
    for (int i = 0; i < 12; ++i) {
        c->hole_axis[i] = v3norm(raw[i]);
        vec3_t a = v3add(c->center,
                         v3scale(c->hole_axis[i], (c->r_in + c->r_out) * 0.5f));
        c->hole_anchor_voxel[i] = v3((int)a.x, (int)a.y, (int)a.z);
    }
}

const cage_t *cage_get(void) { return &g_cage; }

static int in_hole_cap(const cage_t *c, vec3_t rel) {
    float d = v3len(rel);
    if (d < 1e-6f) return 0;
    vec3_t n = v3scale(rel, 1.0f / d);
    for (int i = 0; i < SV_NUM_HOLES; ++i)
        if (v3dot(n, c->hole_axis[i]) >= c->hole_cos) return 1;
    return 0;
}

uint8_t cage_voxel_mat(const cage_t *c, int x, int y, int z) {
    vec3_t p = v3sub(voxel_center(x, y, z), c->center);
    float d = v3len(p);
    if (d >= c->r_out) return MAT_EMPTY;
    if (d <  c->r_in)  return MAT_UNKNOWN;
    return in_hole_cap(c, p) ? MAT_EMPTY : MAT_SOLID;
}

/* Solve |o + t d - C|^2 = R^2. Returns number of roots, t[0] <= t[1]. */
static int sphere_roots(vec3_t o, vec3_t d, vec3_t c, float r, float t[2]) {
    vec3_t oc = v3sub(o, c);
    float b = v3dot(oc, d);
    float cc = v3dot(oc, oc) - r * r;
    float disc = b * b - cc;
    if (disc < 0.0f) return 0;
    float s = sqrtf(disc);
    t[0] = -b - s;
    t[1] = -b + s;
    return 2;
}

uint32_t cage_ray_openings(const cage_t *c, const ray_t *r) {
    float t[2];
    if (sphere_roots(r->origin, r->dir, c->center, c->r_out, t) != 2) return 0;
    float te = t[0];
    if (te < r->tmin) te = r->tmin;          /* eye inside outer sphere */
    if (te > r->tmax) return 0;
    vec3_t p = v3add(r->origin, v3scale(r->dir, te));
    vec3_t n = v3norm(v3sub(p, c->center));
    uint32_t mask = 0;
    for (int i = 0; i < SV_NUM_HOLES; ++i)
        if (v3dot(n, c->hole_axis[i]) >= c->hole_cos) mask |= (1u << i);
    return mask;
}

uint8_t cage_ray_query_analytic(const cage_t *c, const ray_t *r,
                                hit_t *hit, uint32_t *openings) {
    uint32_t op = cage_ray_openings(c, r);
    if (openings) *openings = op;

    float t[2];
    if (sphere_roots(r->origin, r->dir, c->center, c->r_out, t) != 2)
        return MAT_EMPTY;
    float te = t[0];
    if (te < r->tmin) te = r->tmin;
    if (te > r->tmax) return MAT_EMPTY;

    vec3_t p = v3add(r->origin, v3scale(r->dir, te));
    vec3_t n = v3norm(v3sub(p, c->center));
    hit->t = te;
    hit->normal = n;
    hit->mat = op ? MAT_UNKNOWN : MAT_SOLID;
    return hit->mat;
}

uint8_t cage_ray_hit_interval(const cage_t *c, const ray_t *r,
                              float t_enter, float t_exit,
                              hit_t *hit, uint32_t *openings) {
    /* Quadratic for the outer sphere; reject rays that never reach r_out. The
     * discriminant test is a few multiplies and the sqrt runs only once a ray
     * is known to intersect, keeping far-away empty nodes cheap. */
    vec3_t oc = v3sub(r->origin, c->center);
    float b = v3dot(oc, r->dir);
    float oc2 = v3dot(oc, oc);
    float disc_out = b * b - (oc2 - c->r_out * c->r_out);
    if (disc_out < 0.0f) return MAT_EMPTY;

    /* sqrt-free reject: evaluate the sphere polynomial q(t)=|o+td-C|^2-r^2 at
     * both ends of the node interval. q(t)=|...|^2-r_out^2. If the segment is
     * fully outside the sphere (q>0 at both ends and the closest point is an
     * endpoint, i.e. the vertex t=-b is outside [te,tx]), there is no hit and
     * no interior entry, so bail before the sqrt / normal / opening work. */
    float q_enter = oc2 - c->r_out * c->r_out + t_enter * (2.0f * b + t_enter);
    float q_exit  = oc2 - c->r_out * c->r_out + t_exit  * (2.0f * b + t_exit);
    float vertex = -b;
    int vertex_inside = (vertex > t_enter && vertex < t_exit);
    if (q_enter > 0.0f && q_exit > 0.0f && !vertex_inside)
        return MAT_EMPTY;

    float so = sqrtf(disc_out);
    float t0 = -b - so, t1 = -b + so;

    /* Shell span overlapping this node: a solid (or non-pierced) hit. Reject
     * nodes whose interval misses the shell before any normal/opening work. */
    float shell_lo = t0 > t_enter ? t0 : t_enter;
    float shell_hi = t1 < t_exit ? t1 : t_exit;
    int shell_hit = shell_lo < shell_hi;

    /* Material/opening identity from the true outer-sphere entry point. */
    float te = t0 >= r->tmin ? t0 : r->tmin;
    vec3_t rel = v3add(oc, v3scale(r->dir, te));   /* entry point - center */
    float rel_len = v3len(rel);
    vec3_t n = rel_len > 1e-9f ? v3scale(rel, 1.0f / rel_len) : v3(0, 0, 1);

    uint32_t op = 0;
    /* Per-axis cone bounds: a unit normal inside the cap around axis a_i must
     * have n[k] within a_i[k]*cos +/- sin on every axis. Rejecting on the first
     * failing axis skips the full dot product for the ~97% of rays that miss. */
    for (int i = 0; i < SV_NUM_HOLES; ++i) {
        const vec3_t *ax = &c->hole_axis[i];
        float lx = ax->x * c->hole_cos, ly = ax->y * c->hole_cos, lz = ax->z * c->hole_cos;
        float s = c->hole_sin;
        if (n.x > lx + s || n.x < lx - s) continue;
        if (n.y > ly + s || n.y < ly - s) continue;
        if (n.z > lz + s || n.z < lz - s) continue;
        if (v3dot(n, c->hole_axis[i]) >= c->hole_cos) op |= (1u << i);
    }

    if (op) {
        /* Opening ray: the shell is pierced, so the ray continues into the
         * interior UNKNOWN region up to the inner sphere. */
        float disc_in = b * b - (oc2 - c->r_in * c->r_in);
        if (disc_in >= 0.0f) {
            float si = sqrtf(disc_in);
            float in_lo = (-b - si > t_enter) ? -b - si : t_enter;
            float in_hi = (-b + si < t_exit) ? -b + si : t_exit;
            if (in_lo < in_hi) {
                if (openings) *openings = op;
                hit->t = in_lo;
                hit->normal = n;
                hit->mat = MAT_UNKNOWN;
                return MAT_UNKNOWN;
            }
        }
    }

    if (!shell_hit) return MAT_EMPTY;
    if (openings) *openings = op;
    hit->t = shell_lo;
    hit->normal = n;
    hit->mat = op ? MAT_UNKNOWN : MAT_SOLID;
    return hit->mat;
}

ray_t camera_ray(const camera_t *cam, int px, int py) {
    vec3_t fwd = v3norm(v3sub(cam->target, cam->eye));
    vec3_t up0 = v3(0.0f, 1.0f, 0.0f);
    vec3_t right = v3norm(v3cross(fwd, up0));
    vec3_t up = v3cross(right, fwd);
    float aspect = (float)cam->width / (float)cam->height;
    float th = tanf(0.5f * cam->fov_y_deg * (float)SV_PI / 180.0f);
    float u = (2.0f * (px + 0.5f) / cam->width  - 1.0f) * aspect * th;
    float v = (1.0f - 2.0f * (py + 0.5f) / cam->height) * th;
    ray_t r;
    r.origin = cam->eye;
    r.dir = v3norm(v3add(v3add(fwd, v3scale(right, u)), v3scale(up, v)));
    r.tmin = 1.0f;
    r.tmax = 4096.0f;
    return r;
}
