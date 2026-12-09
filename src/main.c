#include "common.h"
#include "geometry.h"
#include "octree.h"
#include "render.h"
#include "viewpath.h"
#include "validate.h"
#include "server.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const int VIEWS = 300;
static const unsigned SEED = 20261209u;

static camera_t cli_camera(int width, int height, int view_index) {
    if (view_index >= 0)
        return viewpath_sample(width, height, view_index, VIEWS, SEED);
    camera_t cam;
    vec3_t ctr = v3(SV_GRID_N * 0.5f, SV_GRID_N * 0.5f, SV_GRID_N * 0.5f);
    cam.target = ctr;
    cam.eye = v3add(ctr, v3(0.0f, 120.0f, 460.0f));
    cam.fov_y_deg = 50.0f;
    cam.width = width; cam.height = height;
    return cam;
}

static int cmd_render(int argc, char **argv) {
    int W = 512, H = 512, view = 0, threads = 4;
    const char *out = "comparison.png";
    for (int i = 2; i < argc; ++i) {
        if (!strcmp(argv[i], "-o") && i + 1 < argc) out = argv[++i];
        else if (!strcmp(argv[i], "-w") && i + 1 < argc) W = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-H") && i + 1 < argc) H = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-v") && i + 1 < argc) view = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = atoi(argv[++i]);
    }
    cage_init();
    const cage_t *c = cage_get();
    octree_t ot;
    octree_build(&ot, c);
    fprintf(stderr, "octree: %d leaf bricks, nodes %.1f MiB, bricks %.1f MiB\n",
            ot.num_bricks, ot.node_bytes / 1048576.0, ot.brick_bytes / 1048576.0);

    camera_t cam = cli_camera(W, H, view);
    framebuf_t *fs = framebuf_new(W, H);
    framebuf_t *fa = framebuf_new(W, H);
    render_frame(fs, &cam, BACK_SPARSE, &ot, c, threads);
    render_frame(fa, &cam, BACK_ANALYTIC, &ot, c, threads);

    int cw, ch;
    uint8_t *img = build_comparison_rgb(fs, fa, &cw, &ch);
    if (write_png(out, img, cw, ch, cw * 3) != 0) {
        fprintf(stderr, "failed writing %s\n", out); return 1;
    }
    fprintf(stderr, "wrote %s (%dx%d), visible openings mask=0x%03x\n",
            out, cw, ch, fs->visible_mask);
    for (int i = 0; i < SV_NUM_HOLES; ++i)
        if (fs->visible_mask & (1u << i)) {
            vec3_t a = c->hole_anchor_voxel[i];
            fprintf(stderr, "  opening %2d anchor voxel (%d,%d,%d) -> pixel (%d,%d)\n",
                    i, (int)a.x, (int)a.y, (int)a.z,
                    fs->visible_anchors[i][0], fs->visible_anchors[i][1]);
        }
    sv_free(img, (size_t)cw * ch * 3);
    framebuf_free(fs); framebuf_free(fa);
    octree_free(&ot);
    return 0;
}

static int cmd_validate(int argc, char **argv) {
    int W = 512, H = 512, threads = 4, count = VIEWS;
    for (int i = 2; i < argc; ++i) {
        if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-n") && i + 1 < argc) count = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-w") && i + 1 < argc) W = H = atoi(argv[++i]);
    }
    cage_init();
    const cage_t *c = cage_get();
    size_t before = sv_mem_used();
    octree_t ot;
    octree_build(&ot, c);
    size_t after = sv_mem_used();
    fprintf(stderr, "octree build: %d bricks; tracked growth %.1f MiB\n",
            ot.num_bricks, (after - before) / 1048576.0);

    report_t r = validate_run(&ot, c, W, H, threads, count, SEED, 1);

    printf("\n==== sparseview validation over %d views (%dx%d, %d threads) ====\n",
           r.views, W, H, threads);
    printf("opening set mismatches vs full-precision: %d   %s\n",
           r.opening_mismatches, r.passed_opening ? "PASS" : "FAIL");
    printf("silhouette max deviation: %.3f px, p95 %.3f px   %s (<1 px)\n",
           r.silhouette_max_px, r.silhouette_p95_px,
           r.passed_silhouette ? "PASS" : "FAIL");
    printf("silhouette differing pixels: %d / %d\n",
           r.silhouette_mismatch_px, r.silhouette_checked_px);
    printf("unknown(gray) pixels rendered: %d\n", r.unknown_pixels);
    printf("query time  sparse %.1f ms | dense %.1f ms | analytic %.1f ms\n",
           r.sparse_ms, r.dense_ms, r.analytic_ms);
    printf("sparse/dense ratio: %.1f%%   %s (<=25%%)\n",
           100.0 * r.sparse_ms / r.dense_ms, r.passed_time ? "PASS" : "FAIL");
    printf("sparse frame latency p95 %.2f ms, max %.2f ms   %s (<=32 ms)\n",
           r.sparse_p95_ms, r.sparse_max_ms, r.passed_latency ? "PASS" : "FAIL");
    printf("working set net growth: %.1f MiB   %s (<=220 MiB)\n",
           r.workset_bytes / 1048576.0, r.passed_memory ? "PASS" : "FAIL");
    int all = r.passed_opening && r.passed_silhouette && r.passed_time &&
              r.passed_latency && r.passed_memory;
    printf("overall: %s\n", all ? "PASS" : "FAIL");
    octree_free(&ot);
    return all ? 0 : 2;
}

static int cmd_serve(int argc, char **argv) {
    int port = 8090, threads = 4;
    for (int i = 2; i < argc; ++i) {
        if (!strcmp(argv[i], "-p") && i + 1 < argc) port = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = atoi(argv[++i]);
    }
    cage_init();
    const cage_t *c = cage_get();
    octree_t *ot = sv_malloc(sizeof(octree_t));
    octree_build(ot, c);
    viewer_state_t st;
    st.width = 384; st.height = 384; st.threads = threads;
    st.cam = cli_camera(st.width, st.height, 0);
    st.show_analytic = 1; st.running = 1;
    server_run(ot, c, &st, port);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr,
            "usage:\n"
            "  %s render [-o out.png] [-w px] [-v view_index] [-t threads]\n"
            "  %s validate [-n views] [-t threads] [-w px]\n"
            "  %s serve [-p port] [-t threads]\n", argv[0], argv[0], argv[0]);
        return 1;
    }
    if (!strcmp(argv[1], "render")) return cmd_render(argc, argv);
    if (!strcmp(argv[1], "validate")) return cmd_validate(argc, argv);
    if (!strcmp(argv[1], "serve")) return cmd_serve(argc, argv);
    fprintf(stderr, "unknown command %s\n", argv[1]);
    return 1;
}
