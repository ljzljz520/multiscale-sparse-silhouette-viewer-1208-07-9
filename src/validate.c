#include "validate.h"
#include "viewpath.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <time.h>

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1.0e6;
}

static int is_foreground(uint8_t mat) { return mat != MAT_EMPTY; }

/* Squared Euclidean distance transform of a binary image, 8-connected exact.
 * Two-pass Felzenszwalb-style 1D EDT over rows then columns. */
static float *edt(const uint8_t *mask, int w, int h) {
    int n = w * h;
    float *d = sv_malloc(sizeof(float) * n);
    int *v = sv_malloc(sizeof(int) * (w > h ? w : h));
    float *z = sv_malloc(sizeof(float) * ((w > h ? w : h) + 1));

    for (int i = 0; i < n; ++i) d[i] = mask[i] ? 0.0f : 1e18f;

    /* columns of rows */
    for (int y = 0; y < h; ++y) {
        float *f = d + (size_t)y * w;
        int k = 0; v[0] = 0; z[0] = -1e18f; z[1] = 1e18f;
        for (int q = 1; q < w; ++q) {
            float s;
            for (;;) {
                int p = v[k];
                s = ((float)(q*q - p*p) + f[q] - f[p]) / (2.0f * (q - p));
                if (s <= z[k] && k > 0) { --k; continue; }
                break;
            }
            ++k; v[k] = q; z[k] = s; z[k+1] = 1e18f;
        }
        k = 0;
        for (int q = 0; q < w; ++q) {
            while (z[k+1] < (float)q) ++k;
            int p = v[k];
            int dq = q - p;
            f[q] = (float)(dq*dq) + f[p];
        }
    }
    /* rows of columns */
    for (int x = 0; x < w; ++x) {
        int k = 0; v[0] = 0; z[0] = -1e18f; z[1] = 1e18f;
        for (int q = 1; q < h; ++q) {
            float s;
            for (;;) {
                int p = v[k];
                s = ((float)(q*q - p*p) + d[(size_t)q*w+x] - d[(size_t)p*w+x])
                    / (2.0f * (q - p));
                if (s <= z[k] && k > 0) { --k; continue; }
                break;
            }
            ++k; v[k] = q; z[k] = s; z[k+1] = 1e18f;
        }
        k = 0;
        for (int q = 0; q < h; ++q) {
            while (z[k+1] < (float)q) ++k;
            int p = v[k];
            int dq = q - p;
            d[(size_t)q*w+x] = (float)(dq*dq) + d[(size_t)p*w+x];
        }
    }
    for (int i = 0; i < n; ++i) d[i] = sqrtf(d[i]);
    sv_free(v, sizeof(int) * (w > h ? w : h));
    sv_free(z, sizeof(float) * ((w > h ? w : h) + 1));
    return d;
}

static int cmp_float(const void *a, const void *b) {
    float fa = *(const float *)a, fb = *(const float *)b;
    return (fa > fb) - (fa < fb);
}
static int cmp_double(const void *a, const void *b) {
    double fa = *(const double *)a, fb = *(const double *)b;
    return (fa > fb) - (fa < fb);
}

report_t validate_run(const octree_t *ot, const cage_t *c,
                      int width, int height, int threads, int count,
                      unsigned seed, int verbose) {
    report_t rep;
    memset(&rep, 0, sizeof(rep));
    rep.views = count;
    const int qw = 256, qh = 256;   /* single-threaded query comparison grid */

    framebuf_t *fs = framebuf_new(width, height);
    framebuf_t *fa = framebuf_new(width, height);
    framebuf_t *qs = framebuf_new(qw, qh);
    framebuf_t *qd = framebuf_new(qw, qh);
    framebuf_t *qa = framebuf_new(qw, qh);

    size_t base_rss = sv_rss_bytes();
    size_t peak_rss = base_rss;

    double t_sparse = 0, t_dense = 0, t_analytic = 0;
    double *lat = sv_malloc(sizeof(double) * count);
    float *all_dev = NULL;
    size_t dev_n = 0, dev_cap = 0;

    for (int i = 0; i < count; ++i) {
        camera_t cam = viewpath_sample(width, height, i, count, seed);
        camera_t qcam = cam; qcam.width = qw; qcam.height = qh;

        double a0 = now_ms();
        render_frame(qs, &qcam, BACK_SPARSE, ot, c, 1);
        double a1 = now_ms();
        render_frame(qd, &qcam, BACK_DENSE, ot, c, 1);
        double a2 = now_ms();
        render_frame(qa, &qcam, BACK_ANALYTIC, ot, c, 1);
        double a3 = now_ms();
        t_sparse += a1 - a0;
        t_dense  += a2 - a1;
        t_analytic += a3 - a2;

        /* opening sets must match the full-precision reference exactly */
        if (qs->visible_mask != qa->visible_mask) rep.opening_mismatches++;

        /* timed multithreaded production frame for latency */
        double l0 = now_ms();
        render_frame(fs, &cam, BACK_SPARSE, ot, c, threads);
        double l1 = now_ms();
        lat[i] = l1 - l0;
        render_frame(fa, &cam, BACK_ANALYTIC, ot, c, threads);

        /* foreground masks + symmetric contour distance */
        int n = width * height;
        uint8_t *ms = sv_malloc(n), *ma = sv_malloc(n);
        for (int k = 0; k < n; ++k) {
            ms[k] = is_foreground(fs->px[k].mat);
            ma[k] = is_foreground(fa->px[k].mat);
            if (fs->px[k].mat == MAT_UNKNOWN) rep.unknown_pixels++;
            if (ms[k] != ma[k]) rep.silhouette_mismatch_px++;
        }
        rep.silhouette_checked_px += n;
        float *ds = edt(ms, width, height);
        float *da = edt(ma, width, height);
        if (dev_n + (size_t)n > dev_cap) {
            while (dev_n + (size_t)n > dev_cap)
                dev_cap = dev_cap ? dev_cap * 2 : (size_t)n * 4;
            all_dev = sv_realloc(all_dev, sizeof(float) * dev_n,
                                 sizeof(float) * dev_cap);
        }
        for (int k = 0; k < n; ++k) {
            float dev = 0.0f;
            if (ms[k] && !ma[k]) dev = da[k];
            else if (!ms[k] && ma[k]) dev = ds[k];
            all_dev[dev_n++] = dev;
            if (dev > rep.silhouette_max_px) rep.silhouette_max_px = dev;
        }
        sv_free(ds, sizeof(float) * n);
        sv_free(da, sizeof(float) * n);
        sv_free(ms, n); sv_free(ma, n);

        size_t rss = sv_rss_bytes();
        if (rss > peak_rss) peak_rss = rss;
        if (verbose && (i % 50 == 0 || i == count - 1))
            fprintf(stderr, "  view %4d/%d  sparse %.2f ms  dense %.2f ms\n",
                    i + 1, count, a1 - a0, a2 - a1);
    }

    if (dev_n) {
        qsort(all_dev, dev_n, sizeof(float), cmp_float);
        rep.silhouette_p95_px = all_dev[(size_t)(0.95 * (dev_n - 1))];
    }
    qsort(lat, count, sizeof(double), cmp_double);
    rep.sparse_p95_ms = lat[(size_t)(0.95 * (count - 1))];
    rep.sparse_max_ms = lat[count - 1];
    rep.sparse_ms = t_sparse; rep.dense_ms = t_dense; rep.analytic_ms = t_analytic;

    rep.workset_bytes = peak_rss - base_rss;
    rep.passed_opening = rep.opening_mismatches == 0;
    rep.passed_silhouette = rep.silhouette_max_px < 1.0f;
    rep.passed_time = t_dense > 0 && t_sparse <= 0.25 * t_dense;
    rep.passed_latency = rep.sparse_p95_ms <= 32.0;
    rep.passed_memory = rep.workset_bytes <= (size_t)(220 * 1024 * 1024);

    sv_free(lat, sizeof(double) * count);
    sv_free(all_dev, sizeof(float) * dev_cap);
    framebuf_free(fs); framebuf_free(fa);
    framebuf_free(qs); framebuf_free(qd); framebuf_free(qa);
    return rep;
}
