/* Kernel entry points. Each returns 0 on success, -1 for an unknown variant,
 * other negative values for unsupported shapes. */
#ifndef EOK_KERNELS_H
#define EOK_KERNELS_H

#include <stddef.h>
#include <stdint.h>

/* ---------------------------------------------------------------- K1 */
int k1_ndvi(const char *variant, const uint16_t *b04, const uint16_t *b08, const uint8_t *scl,
            int dn_offset, int H, int W, float *out, int nt);
/* int16 NDVI; 64-pixel group g is written at out + g*gstride (64: plain
 * image, 64*T: one date of the date-blocked stack, out offset by 64*t) */
int k1_ndvi_i16(const uint16_t *b04, const uint16_t *b08, const uint8_t *scl, int dn_offset,
                int H, int W, int16_t *out, size_t gstride, int nt);

/* ---------------------------------------------------------------- K2 */
/* An NDVI stack in any of the study layouts. Element (t, p) lives at
 *   x[(p / 64) * gstride + t * tstride + p % 64]
 *   date-major  : gstride = 64,     tstride = pitch (P, or P + padding)
 *   date-blocked: gstride = 64 * T, tstride = 64                         */
enum { K2_F32 = 0, K2_I16 = 1 };
typedef struct {
    const void *x;
    int type;              /* K2_F32 (NaN = invalid) or K2_I16 (32767 = invalid) */
    int T;
    size_t P;              /* pixels, a multiple of 64 */
    size_t tstride, gstride;
    int pf;                /* software prefetch distance in groups (0 = off) */
    int copyin;            /* strip-mine 4 groups of all dates into an L1 buffer */
} k2_stack;

/* variants: qs_wirth, qs_branchy, qs_branchless, net_scalar (F32 stacks);
 * net_f32 (F32); net_i16, net_f32_i16 (I16: float network on the int16 stack) */
int k2_median(const char *variant, const k2_stack *s, float *out, int nt);
/* the same on groups [g0, g1) in the calling thread (in-core ceilings) */
int k2_median_range(const char *variant, const k2_stack *s, size_t g0, size_t g1, float *out);

/* Raw B04/B08/SCL for the fused kernels.
 *   date-major: b04/b08 planes `pitch` elements apart, SCL planes `spitch`
 *     bytes apart; a group is 64 pixels of one row
 *   blocked (blk != NULL): 2 x 32-pixel blocks, block-major. A block holds,
 *     for each date t, B04[2][32] u16 then B08[2][32] u16 (256 B at t*256),
 *     then the T dates' SCL bytes (16 each, at T*256 + 16t), padded to a
 *     multiple of 64 B: one contiguous stream, 4.25 B per pixel-date, every
 *     band row 64-byte aligned */
#define K2_DATE 256
static inline size_t k2_blk_bytes(int T) { return ((size_t)T * 272 + 63) / 64 * 64; }
typedef struct {
    const uint16_t *b04, *b08;
    const uint8_t *scl;
    size_t pitch, spitch;
    const uint8_t *blk;
    const int *off;        /* per-scene DN offset */
    int T, H, W, pf;
} k2_raw;
/* variants: fused_f32, fused_i16 */
int k2_fused(const char *variant, const k2_raw *r, float *out, int nt);
int k2_fused_range(const char *variant, const k2_raw *r, size_t g0, size_t g1, float *out);
size_t k2_fused_groups(const k2_raw *r);

/* instrumented quickselect (untimed): comparisons and swaps over groups
 * [gid0, gid0 + n) of a float stack, for the RQ3 work regressors */
void k2s_qs_count(int branchy, const float *x, size_t ts, size_t gstride, int T, size_t gid0,
                  size_t n_groups, long *ncmp, long *nswp);

int k2_network_T(void);
int k2_network_len(void);

/* ------------------------------------------------------------ layouts */
/* date-major (any pitch) -> date-major with another pitch, or -> blocked */
void lay_repitch(const void *src, size_t spitch, void *dst, size_t dpitch, int T, size_t P,
                 size_t esize, int nt);
void lay_to_blocked(const void *src, size_t pitch, void *dst, int T, size_t P, size_t esize,
                    int nt);
/* raw planes -> fused blocked records */
void lay_raw_to_blocked(const uint16_t *b04, const uint16_t *b08, const uint8_t *scl,
                        size_t pitch, size_t spitch, int T, int H, int W, uint8_t *blk, int nt);

/* ---------------------------------------------------------------- K3 */
typedef struct {
    float *f1, *f2;          /* H*W floats each (K3 sep) */
    double *d1, *d2;         /* (H+1)*(W+1) doubles each (K3 sat64) */
} k3_scratch;

void k3_stats(const float *x, size_t npx, int nt, double *mean, double *sd, long *n);
int k3_gistar(const char *variant, const float *x, float *z, int H, int W, int r, int nt,
              k3_scratch *scr);

#endif
