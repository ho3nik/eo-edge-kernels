/* Layout transforms for the K2 study. They run before timing (or, in the
 * end-to-end pipeline, as part of decode); their own cost is reported
 * separately as the price of a separate re-layout pass. */
#include <stdint.h>
#include <string.h>
#include "kernels.h"
#include "par.h"

#define G 64

typedef struct {
    const char *src;
    char *dst;
    size_t spitch, dpitch, esize, P;
    int T;
} lay_ctx;

/* one date per call unit: copy plane t to its new pitch */
static void repitch_fn(size_t lo, size_t hi, int tid, void *p) {
    lay_ctx *c = (lay_ctx *)p;
    (void)tid;
    for (size_t t = lo; t < hi; t++)
        memcpy(c->dst + t * c->dpitch * c->esize, c->src + t * c->spitch * c->esize, c->P * c->esize);
}

void lay_repitch(const void *src, size_t spitch, void *dst, size_t dpitch, int T, size_t P,
                 size_t esize, int nt) {
    lay_ctx c = {src, dst, spitch, dpitch, esize, P, T};
    eok_parallel_for((size_t)T, nt, 1, repitch_fn, &c);
}

/* groups [lo, hi): dst[g][t][64] = src[t*pitch + 64g + l] */
static void blocked_fn(size_t lo, size_t hi, int tid, void *p) {
    lay_ctx *c = (lay_ctx *)p;
    (void)tid;
    const size_t gb = G * c->esize;
    for (size_t g = lo; g < hi; g++)
        for (int t = 0; t < c->T; t++)
            memcpy(c->dst + (g * c->T + (size_t)t) * gb, c->src + ((size_t)t * c->spitch + g * G) * c->esize, gb);
}

void lay_to_blocked(const void *src, size_t pitch, void *dst, int T, size_t P, size_t esize,
                    int nt) {
    lay_ctx c = {src, dst, pitch, 0, esize, P, T};
    eok_parallel_for(P / G, nt, 1, blocked_fn, &c);
}

typedef struct {
    const uint16_t *b04, *b08;
    const uint8_t *scl;
    size_t pitch, spitch;
    int T, H, W;
    uint8_t *blk;
} raw_ctx;

/* block (bi, bj) covers rows 2bi..2bi+1, cols 32bj..32bj+31 (see k2_raw in
 * kernels.h): per date B04 row 0 | row 1 | B08 row 0 | row 1, 64 B each, then
 * the dates' SCL bytes, then padding */
static void raw_fn(size_t lo, size_t hi, int tid, void *p) {
    raw_ctx *c = (raw_ctx *)p;
    (void)tid;
    const size_t bw = (size_t)c->W / 32, bb = k2_blk_bytes(c->T);
    for (size_t g = lo; g < hi; g++) {
        const size_t bi = g / bw, bj = g % bw;
        uint8_t *blk = c->blk + g * bb;
        for (int t = 0; t < c->T; t++) {
            uint8_t *rec = blk + (size_t)t * K2_DATE;
            for (int row = 0; row < 2; row++) {
                size_t src = (size_t)t * c->pitch + (2 * bi + (size_t)row) * c->W + 32 * bj;
                memcpy(rec + 64 * row, c->b04 + src, 64);
                memcpy(rec + 128 + 64 * row, c->b08 + src, 64);
            }
            memcpy(blk + (size_t)c->T * K2_DATE + (size_t)t * 16,
                   c->scl + (size_t)t * c->spitch + bi * (size_t)(c->W / 2) + 16 * bj, 16);
        }
        memset(blk + (size_t)c->T * 272, 0, bb - (size_t)c->T * 272);
    }
}

void lay_raw_to_blocked(const uint16_t *b04, const uint16_t *b08, const uint8_t *scl,
                        size_t pitch, size_t spitch, int T, int H, int W, uint8_t *blk, int nt) {
    raw_ctx c = {b04, b08, scl, pitch, spitch, T, H, W, blk};
    eok_parallel_for((size_t)(H / 2) * (size_t)(W / 32), nt, 1, raw_fn, &c);
}
