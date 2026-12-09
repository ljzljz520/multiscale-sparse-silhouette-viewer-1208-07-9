#ifndef SPARSEVIEW_SERVER_H
#define SPARSEVIEW_SERVER_H

#include "common.h"
#include "geometry.h"
#include "octree.h"
#include "render.h"

typedef struct {
    camera_t cam;
    int width;
    int height;
    int threads;
    int show_analytic;   /* reference panel on/off */
    int running;
} viewer_state_t;

void server_run(const octree_t *ot, const cage_t *c, viewer_state_t *st,
                int port);

#endif
