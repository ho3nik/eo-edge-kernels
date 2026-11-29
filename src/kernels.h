/* Kernel entry points. Each returns 0 on success, -1 for an unknown variant. */
#ifndef EOK_KERNELS_H
#define EOK_KERNELS_H

#include <stddef.h>
#include <stdint.h>

/* scratch buffers a variant may need, allocated by the caller */
typedef struct {
    float *f1, *f2;          /* H*W floats each (K3 sep) */
    double *d1, *d2;         /* (H+1)*(W+1) doubles each (K3 sat64) */
} k3_scratch;

int k1_ndvi(const char *variant, const uint16_t *b04, const uint16_t *b08, const uint8_t *scl,
            int dn_offset, int H, int W, float *out, int nt);
int k1_ndvi_i16(const uint16_t *b04, const uint16_t *b08, const uint8_t *scl, int dn_offset,
                int H, int W, int16_t *out, int nt);
int k1_ndvi_bip(const uint16_t *bip, int N, const uint8_t *scl, int dn_offset, int H, int W,
                float *out, int nt);

int k2_median_pm(const char *variant, const float *pm, int T, size_t P, float *out, int nt);
int k2_median_dm(const char *variant, const float *dm, int T, size_t P, float *out, int nt);
int k2_median_dm_i16(const int16_t *dm, int T, size_t P, float *out, int nt);
int k2_median_fused(const char *variant, const uint16_t *b04, const uint16_t *b08,
                    const uint8_t *scl, const int *dn_offset, int T, int H, int W,
                    float *out, int nt);
int k2_network_T(void);
int k2_network_len(void);

void k3_stats(const float *x, size_t npx, int nt, double *mean, double *sd, long *n);
int k3_gistar(const char *variant, const float *x, float *z, int H, int W, int r, int nt,
              k3_scratch *scr);

#endif
