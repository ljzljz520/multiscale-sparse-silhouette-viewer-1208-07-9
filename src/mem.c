#include "common.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <unistd.h>

/* ---- tracked allocations -------------------------------------------------- */

static size_t g_used = 0;

static size_t add_used(size_t n) {
    size_t prev;
    __atomic_add_fetch(&g_used, n, __ATOMIC_RELAXED);
    prev = g_used;
    return prev;
}

void *sv_malloc(size_t n) {
    void *p = malloc(n);
    if (p) add_used(n);
    return p;
}
void *sv_calloc(size_t n, size_t s) {
    void *p = calloc(n, s);
    if (p) add_used(n * s);
    return p;
}
void *sv_realloc(void *p, size_t old_n, size_t new_n) {
    void *q = realloc(p, new_n);
    if (q) {
        if (new_n > old_n) add_used(new_n - old_n);
        else __atomic_sub_fetch(&g_used, old_n - new_n, __ATOMIC_RELAXED);
    }
    return q;
}
void sv_free(void *p, size_t n) {
    if (!p) return;
    free(p);
    __atomic_sub_fetch(&g_used, n, __ATOMIC_RELAXED);
}
size_t sv_mem_used(void) { return g_used; }

size_t sv_rss_bytes(void) {
    FILE *f = fopen("/proc/self/statm", "r");
    if (!f) return 0;
    long size_pages, resident = 0;
    int got = fscanf(f, "%ld %ld", &size_pages, &resident);
    fclose(f);
    if (got != 2) return 0;
    long page = 4096;
    FILE *p = fopen("/proc/self/pagemap", "r");
    if (p) fclose(p);
    const long ps = sysconf(_SC_PAGESIZE);
    if (ps > 0) page = ps;
    return (size_t)resident * (size_t)page;
}
