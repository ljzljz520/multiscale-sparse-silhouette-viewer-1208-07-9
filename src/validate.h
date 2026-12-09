#ifndef SPARSEVIEW_VALIDATE_H
#define SPARSEVIEW_VALIDATE_H

#include "render.h"

typedef struct {
    int   views;
    int   opening_mismatches;
    int   silhouette_mismatch_px;  /* pixels where solid silhouette differs */
    int   silhouette_checked_px;
    float silhouette_max_px;       /* max symmetric distance, pixels */
    float silhouette_p95_px;
    int   unknown_pixels;
    double sparse_ms;
    double dense_ms;
    double analytic_ms;
    double sparse_p95_ms;
    double sparse_max_ms;
    size_t workset_bytes;          /* octree + render buffers net growth */
    int    passed_opening;
    int    passed_silhouette;
    int    passed_time;
    int    passed_latency;
    int    passed_memory;
} report_t;

/* Runs the fixed 300-view sequence on all three backends and validates. */
report_t validate_run(const octree_t *ot, const cage_t *c,
                      int width, int height, int threads, int count,
                      unsigned seed, int verbose);

#endif
