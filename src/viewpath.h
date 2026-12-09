#ifndef SPARSEVIEW_VIEWPATH_H
#define SPARSEVIEW_VIEWPATH_H

#include "common.h"

/* Deterministic orbit of `count` viewpoints. Radius oscillates between a near
 * and far pull so the camera shuttles in and out of the model. */
camera_t *viewpath_make(int width, int height, int count, unsigned seed);

/* A single viewpoint from the same sequence, for interactive reuse. */
camera_t viewpath_sample(int width, int height, int index, int count,
                         unsigned seed);

#endif
