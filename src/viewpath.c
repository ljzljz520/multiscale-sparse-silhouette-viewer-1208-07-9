#include "viewpath.h"
#include <stdlib.h>

static uint32_t lcg_state;
static float rnd(void) {
    lcg_state = lcg_state * 1103515245u + 12345u;
    return (lcg_state >> 8) * (1.0f / 16777216.0f);
}

camera_t viewpath_sample(int width, int height, int i, int count,
                         unsigned seed) {
    lcg_state = seed + (uint32_t)i * 2654435761u;
    /* golden-angle spiral on the sphere for even full-sphere coverage */
    float golden = (float)SV_PI * (3.0f - sqrtf(5.0f));
    float yy = 1.0f - (float)(i + 0.5) / (float)count * 2.0f;
    float rr = sqrtf(fmaxf(0.0f, 1.0f - yy * yy));
    float theta = golden * i;
    vec3_t dir = v3(cosf(theta) * rr, yy, sinf(theta) * rr);

    /* shuttle between near (430) and far (980) viewpoints */
    float phase = 0.5f - 0.5f * cosf(2.0f * (float)SV_PI * i / 24.0f);
    float jitter = (rnd() - 0.5f) * 24.0f;
    float radius = 430.0f + (980.0f - 430.0f) * phase + jitter;

    vec3_t ctr = v3(SV_GRID_N * 0.5f, SV_GRID_N * 0.5f, SV_GRID_N * 0.5f);
    camera_t cam;
    cam.eye = v3add(ctr, v3scale(dir, radius));
    cam.target = ctr;
    cam.fov_y_deg = 50.0f;
    cam.width = width;
    cam.height = height;
    return cam;
}

camera_t *viewpath_make(int width, int height, int count, unsigned seed) {
    camera_t *cams = sv_malloc(sizeof(camera_t) * count);
    for (int i = 0; i < count; ++i)
        cams[i] = viewpath_sample(width, height, i, count, seed);
    return cams;
}
