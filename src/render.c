#include "render.h"
#include <png.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <stdio.h>

framebuf_t *framebuf_new(int w, int h) {
    framebuf_t *fb = sv_calloc(1, sizeof(framebuf_t));
    fb->width = w; fb->height = h;
    fb->px = sv_calloc((size_t)w * h, sizeof(pixel_t));
    for (int i = 0; i < SV_MAX_HOLES; ++i) {
        fb->visible_anchors[i][0] = -1;
        fb->visible_anchors[i][1] = -1;
    }
    return fb;
}

void framebuf_free(framebuf_t *fb) {
    if (!fb) return;
    sv_free(fb->px, (size_t)fb->width * fb->height * sizeof(pixel_t));
    sv_free(fb, sizeof(framebuf_t));
}

static void shade(uint8_t rgb[3], uint8_t mat, vec3_t normal, vec3_t ray_dir) {
    if (mat == MAT_UNKNOWN) { rgb[0] = 150; rgb[1] = 150; rgb[2] = 158; return; }
    if (mat == MAT_EMPTY)   { rgb[0] = 12;  rgb[1] = 14;  rgb[2] = 20;  return; }
    float diff = fmaxf(0.0f, v3dot(normal, v3scale(ray_dir, -1.0f)));
    float light = 0.45f + 0.55f * diff;
    rgb[0] = (uint8_t)(90 * light + 30);
    rgb[1] = (uint8_t)(150 * light + 40);
    rgb[2] = (uint8_t)(220 * light + 35);
}

static inline uint8_t run_query(backend_t backend, const octree_t *ot,
                                const cage_t *c, const ray_t *r,
                                hit_t *h, uint32_t *op) {
    if (backend == BACK_SPARSE)
        return octree_query(ot, c, r, h, op);
    if (backend == BACK_DENSE)
        return dense_query(c, r, h, op);
    return cage_ray_query_analytic(c, r, h, op);
}

typedef struct {
    framebuf_t *fb;
    const camera_t *cam;
    backend_t backend;
    const octree_t *ot;
    const cage_t *c;
    int y0, y1;
    uint32_t mask;
} job_t;

static void render_rows(job_t *j) {
    for (int y = j->y0; y < j->y1; ++y)
        for (int x = 0; x < j->fb->width; ++x) {
            ray_t r = camera_ray(j->cam, x, y);
            hit_t h; uint32_t op = 0;
            uint8_t m = run_query(j->backend, j->ot, j->c, &r, &h, &op);
            pixel_t *p = &j->fb->px[(size_t)y * j->fb->width + x];
            p->mat = m;
            p->openings = op;
            if (m != MAT_EMPTY) p->depth = h.t; else p->depth = 1e30f;
            if (m == MAT_SOLID) {
                /* analytic surface normal from the shared cage definition */
                vec3_t hp = v3add(r.origin, v3scale(r.dir, h.t));
                vec3_t n = v3norm(v3sub(hp, j->c->center));
                shade(p->rgb, m, n, r.dir);
            }
            else if (m == MAT_UNKNOWN) shade(p->rgb, m, h.normal, r.dir);
            else shade(p->rgb, m, v3(0,0,0), r.dir);
            if (op) j->mask |= op;
        }
}

typedef struct {
    pthread_t th;
    job_t job;
} worker_t;

static void *worker_main(void *arg) {
    render_rows((job_t *)arg);
    return NULL;
}

void render_frame(framebuf_t *fb, const camera_t *cam, backend_t backend,
                  const octree_t *ot, const cage_t *c, int threads) {
    memset(fb->px, 0, (size_t)fb->width * fb->height * sizeof(pixel_t));
    fb->visible_mask = 0;
    for (int i = 0; i < SV_MAX_HOLES; ++i) {
        fb->visible_anchors[i][0] = -1;
        fb->visible_anchors[i][1] = -1;
        fb->visible_anchor_px[i] = 0;
    }
    if (threads < 1) threads = 1;
    if (threads > fb->height) threads = fb->height;

    worker_t *wk = sv_calloc(threads, sizeof(worker_t));
    int rows = fb->height / threads;
    for (int t = 0; t < threads; ++t) {
        job_t *j = &wk[t].job;
        j->fb = fb; j->cam = cam; j->backend = backend;
        j->ot = ot; j->c = c; j->mask = 0;
        j->y0 = t * rows;
        j->y1 = (t == threads - 1) ? fb->height : (t + 1) * rows;
        if (threads == 1) { render_rows(j); continue; }
        pthread_create(&wk[t].th, NULL, worker_main, j);
    }
    uint32_t mask = 0;
    for (int t = 0; t < threads; ++t) {
        if (threads > 1) pthread_join(wk[t].th, NULL);
        mask |= wk[t].job.mask;
    }
    sv_free(wk, threads * sizeof(worker_t));
    fb->visible_mask = mask;

    /* project opening anchors and keep the anchor pixel if any pixel in the
     * frame actually saw that opening */
    for (int h = 0; h < SV_NUM_HOLES; ++h) {
        if (!(mask & (1u << h))) continue;
        vec3_t a = voxel_center((int)c->hole_anchor_voxel[h].x,
                                (int)c->hole_anchor_voxel[h].y,
                                (int)c->hole_anchor_voxel[h].z);
        vec3_t fwd = v3norm(v3sub(cam->target, cam->eye));
        vec3_t right = v3norm(v3cross(fwd, v3(0,1,0)));
        vec3_t up = v3cross(right, fwd);
        vec3_t rel = v3sub(a, cam->eye);
        float zc = v3dot(rel, fwd);
        if (zc <= 1.0f) continue;
        float th = tanf(0.5f * cam->fov_y_deg * (float)SV_PI / 180.0f);
        float aspect = (float)cam->width / cam->height;
        float nx = v3dot(rel, right) / (zc * aspect * th);
        float ny = v3dot(rel, up) / (zc * th);
        int px = (int)((nx + 1.0f) * 0.5f * cam->width);
        int py = (int)((1.0f - ny) * 0.5f * cam->height);
        if (px >= 0 && px < cam->width && py >= 0 && py < cam->height) {
            fb->visible_anchors[h][0] = px;
            fb->visible_anchors[h][1] = py;
            fb->visible_anchor_px[h] = 1;
        }
    }
}

int write_png(const char *path, const uint8_t *rgb, int w, int h, int stride) {
    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    png_structp p = png_create_write_struct(PNG_LIBPNG_VER_STRING, NULL, NULL, NULL);
    png_infop info = png_create_info_struct(p);
    if (setjmp(png_jmpbuf(p))) { png_destroy_write_struct(&p, &info); fclose(f); return -1; }
    png_init_io(p, f);
    png_set_IHDR(p, info, w, h, 8, PNG_COLOR_TYPE_RGB, PNG_INTERLACE_NONE,
                 PNG_COMPRESSION_TYPE_DEFAULT, PNG_FILTER_TYPE_DEFAULT);
    png_write_info(p, info);
    for (int y = 0; y < h; ++y)
        png_write_row(p, (png_bytep)(rgb + (size_t)y * stride));
    png_write_end(p, NULL);
    png_destroy_write_struct(&p, &info);
    fclose(f);
    return 0;
}

/* comparison: sparse | reference | difference heat map */
uint8_t *build_comparison_rgb(const framebuf_t *a, const framebuf_t *b,
                              int *out_w, int *out_h) {
    int w = a->width, h = a->height;
    int W = w * 3 + 16, H = h;
    uint8_t *img = sv_calloc((size_t)W * H, 3);
    const int g1 = w, g2 = w + 8;          /* two 8px white separators */
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x) {
            uint8_t *dst = &img[((size_t)y * W + x) * 3];
            int panel, sx;
            if (x < g1) { panel = 0; sx = x; }
            else if (x < g2) { dst[0]=255;dst[1]=255;dst[2]=255; continue; }
            else if (x < g2 + w) { panel = 1; sx = x - g2; }
            else if (x < g2 + w + 8) { dst[0]=255;dst[1]=255;dst[2]=255; continue; }
            else { panel = 2; sx = x - (g2 + w + 8); }
            const pixel_t *pa = &a->px[(size_t)y * w + sx];
            const pixel_t *pb = &b->px[(size_t)y * w + sx];
            if (panel == 0) { memcpy(dst, pa->rgb, 3); }
            else if (panel == 1) { memcpy(dst, pb->rgb, 3); }
            else {
                if (pa->mat != pb->mat) { dst[0]=255; dst[1]=64; dst[2]=64; }
                else {
                    int d = abs((int)pa->rgb[0] - (int)pb->rgb[0]);
                    dst[0] = (uint8_t)d; dst[1] = (uint8_t)(d*2); dst[2] = (uint8_t)d;
                }
            }
        }
    *out_w = W; *out_h = H;
    return img;
}
