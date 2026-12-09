#ifndef SPARSEVIEW_RENDER_H
#define SPARSEVIEW_RENDER_H

#include "common.h"
#include "geometry.h"
#include "octree.h"

typedef enum {
    BACK_SPARSE = 0,
    BACK_DENSE  = 1,
    BACK_ANALYTIC = 2
} backend_t;

typedef struct {
    uint8_t rgb[3];
    uint8_t mat;
    float   depth;
    uint32_t openings;
} pixel_t;

typedef struct {
    pixel_t *px;
    int width, height;
    uint32_t visible_mask;          /* union over pixels */
    int visible_anchors[SV_MAX_HOLES][2]; /* pixel coord of each visible hole anchor, -1 if none */
    int visible_anchor_px[SV_MAX_HOLES];  /* number of pixels marking that hole */
} framebuf_t;

framebuf_t *framebuf_new(int w, int h);
void        framebuf_free(framebuf_t *fb);

/* Render one camera with the given backend. threads=1 runs inline. */
void render_frame(framebuf_t *fb, const camera_t *cam, backend_t backend,
                  const octree_t *ot, const cage_t *c, int threads);

/* Write an RGB PNG. Returns 0 on success. */
int write_png(const char *path, const uint8_t *rgb, int w, int h, int stride);

/* Build a side-by-side inspection image: sparse render | reference | diff.
 * Caller supplies the three rendered frame buffers (same size). */
uint8_t *build_comparison_rgb(const framebuf_t *sparse,
                              const framebuf_t *reference,
                              int *out_w, int *out_h);

#endif
