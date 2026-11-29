/* Minimal portable SIMD layer: NEON (aarch64), AVX-512BW, AVX2, scalar.
 *
 * Two lane types are enough for every kernel here:
 *   vi16  : int16 lanes   (sorting network on quantized NDVI, min/max)
 *   vf32  : float32 lanes (NDVI, float sorting network)
 * VI16_LANES / VF32_LANES give the lane counts for the compiled ISA.
 * Everything is unaligned load/store, so callers need no alignment.
 */
#ifndef EOK_SIMD_H
#define EOK_SIMD_H

#include <stdint.h>
#include <string.h>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define EOK_ISA "neon"
#define VI16_LANES 8
#define VF32_LANES 4
typedef int16x8_t vi16;
typedef float32x4_t vf32;
typedef uint32x4_t vm32;                     /* float compare mask */
static inline vi16 vi16_load(const int16_t *p) { return vld1q_s16(p); }
static inline void vi16_store(int16_t *p, vi16 v) { vst1q_s16(p, v); }
static inline vi16 vi16_set1(int16_t x) { return vdupq_n_s16(x); }
static inline vi16 vi16_min(vi16 a, vi16 b) { return vminq_s16(a, b); }
static inline vi16 vi16_max(vi16 a, vi16 b) { return vmaxq_s16(a, b); }
static inline vf32 vf32_load(const float *p) { return vld1q_f32(p); }
static inline void vf32_store(float *p, vf32 v) { vst1q_f32(p, v); }
static inline vf32 vf32_set1(float x) { return vdupq_n_f32(x); }
static inline vf32 vf32_min(vf32 a, vf32 b) { return vminq_f32(a, b); }
static inline vf32 vf32_max(vf32 a, vf32 b) { return vmaxq_f32(a, b); }
static inline vf32 vf32_add(vf32 a, vf32 b) { return vaddq_f32(a, b); }
static inline vf32 vf32_sub(vf32 a, vf32 b) { return vsubq_f32(a, b); }
static inline vf32 vf32_mul(vf32 a, vf32 b) { return vmulq_f32(a, b); }
static inline vf32 vf32_fma(vf32 a, vf32 b, vf32 c) { return vfmaq_f32(c, a, b); } /* a*b+c */
static inline vf32 vf32_div(vf32 a, vf32 b) { return vdivq_f32(a, b); }
/* reciprocal estimate (~8 bits) + two Newton steps (~16, then ~23 bits) */
static inline vf32 vf32_rcp_nr(vf32 b) {
    vf32 r = vrecpeq_f32(b);
    r = vmulq_f32(r, vrecpsq_f32(b, r));
    return vmulq_f32(r, vrecpsq_f32(b, r));
}
/* load VF32_LANES uint16 / int16 and convert to float */
static inline vf32 vf32_from_u16(const uint16_t *p) {
    return vcvtq_f32_u32(vmovl_u16(vld1_u16(p)));
}
static inline vf32 vf32_from_i16(const int16_t *p) {
    return vcvtq_f32_s32(vmovl_s16(vld1_s16(p)));
}
/* NaN -> +inf, so invalid values sort to the top of the network */
static inline vf32 vf32_nan_to_inf(vf32 v) {
    return vbslq_f32(vceqq_f32(v, v), v, vdupq_n_f32(__builtin_inff()));
}
/* per-lane counters of valid values (v < sentinel) */
typedef int32x4_t vk32;
static inline vk32 vk32_zero(void) { return vdupq_n_s32(0); }
static inline vk32 vk32_count_lt(vk32 k, vf32 v, vf32 lim) {
    return vsubq_s32(k, vreinterpretq_s32_u32(vcltq_f32(v, lim)));
}
static inline void vk32_store(int32_t *p, vk32 k) { vst1q_s32(p, k); }
typedef int16x8_t vk16;
static inline vk16 vk16_zero(void) { return vdupq_n_s16(0); }
static inline vk16 vk16_count_lt(vk16 k, vi16 v, vi16 lim) {
    return vsubq_s16(k, vreinterpretq_s16_u16(vcltq_s16(v, lim)));
}
static inline void vk16_store(int16_t *p, vk16 k) { vst1q_s16(p, k); }
/* two float vectors -> one int16 vector: round to nearest, saturate */
static inline vi16 vi16_from_f32x2(vf32 lo, vf32 hi) {
    return vcombine_s16(vqmovn_s32(vcvtnq_s32_f32(lo)), vqmovn_s32(vcvtnq_s32_f32(hi)));
}
#elif defined(__AVX512BW__) && defined(__AVX512F__)
#include <immintrin.h>
#define EOK_ISA "avx512"
#define VI16_LANES 32
#define VF32_LANES 16
typedef __m512i vi16;
typedef __m512 vf32;
static inline vi16 vi16_load(const int16_t *p) { return _mm512_loadu_si512((const void *)p); }
static inline void vi16_store(int16_t *p, vi16 v) { _mm512_storeu_si512((void *)p, v); }
static inline vi16 vi16_set1(int16_t x) { return _mm512_set1_epi16(x); }
static inline vi16 vi16_min(vi16 a, vi16 b) { return _mm512_min_epi16(a, b); }
static inline vi16 vi16_max(vi16 a, vi16 b) { return _mm512_max_epi16(a, b); }
static inline vf32 vf32_load(const float *p) { return _mm512_loadu_ps(p); }
static inline void vf32_store(float *p, vf32 v) { _mm512_storeu_ps(p, v); }
static inline vf32 vf32_set1(float x) { return _mm512_set1_ps(x); }
static inline vf32 vf32_min(vf32 a, vf32 b) { return _mm512_min_ps(a, b); }
static inline vf32 vf32_max(vf32 a, vf32 b) { return _mm512_max_ps(a, b); }
static inline vf32 vf32_add(vf32 a, vf32 b) { return _mm512_add_ps(a, b); }
static inline vf32 vf32_sub(vf32 a, vf32 b) { return _mm512_sub_ps(a, b); }
static inline vf32 vf32_mul(vf32 a, vf32 b) { return _mm512_mul_ps(a, b); }
static inline vf32 vf32_fma(vf32 a, vf32 b, vf32 c) { return _mm512_fmadd_ps(a, b, c); }
static inline vf32 vf32_div(vf32 a, vf32 b) { return _mm512_div_ps(a, b); }
/* rcp14 (~14 bits) + one Newton step (~23 bits) */
static inline vf32 vf32_rcp_nr(vf32 b) {
    vf32 r = _mm512_rcp14_ps(b);
    return _mm512_mul_ps(r, _mm512_fnmadd_ps(b, r, _mm512_set1_ps(2.0f)));
}
static inline vf32 vf32_from_u16(const uint16_t *p) {
    return _mm512_cvtepi32_ps(_mm512_cvtepu16_epi32(_mm256_loadu_si256((const __m256i *)p)));
}
static inline vf32 vf32_from_i16(const int16_t *p) {
    return _mm512_cvtepi32_ps(_mm512_cvtepi16_epi32(_mm256_loadu_si256((const __m256i *)p)));
}
static inline vf32 vf32_nan_to_inf(vf32 v) {
    return _mm512_mask_blend_ps(_mm512_cmp_ps_mask(v, v, _CMP_ORD_Q),
                                _mm512_set1_ps(__builtin_inff()), v);
}
typedef __m512i vk32;
static inline vk32 vk32_zero(void) { return _mm512_setzero_si512(); }
static inline vk32 vk32_count_lt(vk32 k, vf32 v, vf32 lim) {
    return _mm512_mask_add_epi32(k, _mm512_cmp_ps_mask(v, lim, _CMP_LT_OQ), k, _mm512_set1_epi32(1));
}
static inline void vk32_store(int32_t *p, vk32 k) { _mm512_storeu_si512((void *)p, k); }
typedef __m512i vk16;
static inline vk16 vk16_zero(void) { return _mm512_setzero_si512(); }
static inline vk16 vk16_count_lt(vk16 k, vi16 v, vi16 lim) {
    return _mm512_mask_add_epi16(k, _mm512_cmplt_epi16_mask(v, lim), k, _mm512_set1_epi16(1));
}
static inline void vk16_store(int16_t *p, vk16 k) { _mm512_storeu_si512((void *)p, k); }
static inline vi16 vi16_from_f32x2(vf32 lo, vf32 hi) {
    __m256i a = _mm512_cvtsepi32_epi16(_mm512_cvtps_epi32(lo));
    __m256i b = _mm512_cvtsepi32_epi16(_mm512_cvtps_epi32(hi));
    return _mm512_inserti64x4(_mm512_castsi256_si512(a), b, 1);
}
#elif defined(__AVX2__)
#include <immintrin.h>
#define EOK_ISA "avx2"
#define VI16_LANES 16
#define VF32_LANES 8
typedef __m256i vi16;
typedef __m256 vf32;
static inline vi16 vi16_load(const int16_t *p) { return _mm256_loadu_si256((const __m256i *)p); }
static inline void vi16_store(int16_t *p, vi16 v) { _mm256_storeu_si256((__m256i *)p, v); }
static inline vi16 vi16_set1(int16_t x) { return _mm256_set1_epi16(x); }
static inline vi16 vi16_min(vi16 a, vi16 b) { return _mm256_min_epi16(a, b); }
static inline vi16 vi16_max(vi16 a, vi16 b) { return _mm256_max_epi16(a, b); }
static inline vf32 vf32_load(const float *p) { return _mm256_loadu_ps(p); }
static inline void vf32_store(float *p, vf32 v) { _mm256_storeu_ps(p, v); }
static inline vf32 vf32_set1(float x) { return _mm256_set1_ps(x); }
static inline vf32 vf32_min(vf32 a, vf32 b) { return _mm256_min_ps(a, b); }
static inline vf32 vf32_max(vf32 a, vf32 b) { return _mm256_max_ps(a, b); }
static inline vf32 vf32_add(vf32 a, vf32 b) { return _mm256_add_ps(a, b); }
static inline vf32 vf32_sub(vf32 a, vf32 b) { return _mm256_sub_ps(a, b); }
static inline vf32 vf32_mul(vf32 a, vf32 b) { return _mm256_mul_ps(a, b); }
static inline vf32 vf32_fma(vf32 a, vf32 b, vf32 c) { return _mm256_fmadd_ps(a, b, c); }
static inline vf32 vf32_div(vf32 a, vf32 b) { return _mm256_div_ps(a, b); }
static inline vf32 vf32_rcp_nr(vf32 b) {
    vf32 r = _mm256_rcp_ps(b);
    return _mm256_mul_ps(r, _mm256_fnmadd_ps(b, r, _mm256_set1_ps(2.0f)));
}
static inline vf32 vf32_from_u16(const uint16_t *p) {
    return _mm256_cvtepi32_ps(_mm256_cvtepu16_epi32(_mm_loadu_si128((const __m128i *)p)));
}
static inline vf32 vf32_from_i16(const int16_t *p) {
    return _mm256_cvtepi32_ps(_mm256_cvtepi16_epi32(_mm_loadu_si128((const __m128i *)p)));
}
static inline vf32 vf32_nan_to_inf(vf32 v) {
    return _mm256_blendv_ps(_mm256_set1_ps(__builtin_inff()), v, _mm256_cmp_ps(v, v, _CMP_ORD_Q));
}
typedef __m256i vk32;
static inline vk32 vk32_zero(void) { return _mm256_setzero_si256(); }
static inline vk32 vk32_count_lt(vk32 k, vf32 v, vf32 lim) {
    return _mm256_sub_epi32(k, _mm256_castps_si256(_mm256_cmp_ps(v, lim, _CMP_LT_OQ)));
}
static inline void vk32_store(int32_t *p, vk32 k) { _mm256_storeu_si256((__m256i *)p, k); }
typedef __m256i vk16;
static inline vk16 vk16_zero(void) { return _mm256_setzero_si256(); }
static inline vk16 vk16_count_lt(vk16 k, vi16 v, vi16 lim) {
    return _mm256_sub_epi16(k, _mm256_cmpgt_epi16(lim, v));
}
static inline void vk16_store(int16_t *p, vk16 k) { _mm256_storeu_si256((__m256i *)p, k); }
static inline vi16 vi16_from_f32x2(vf32 lo, vf32 hi) {
    __m256i p = _mm256_packs_epi32(_mm256_cvtps_epi32(lo), _mm256_cvtps_epi32(hi));
    return _mm256_permute4x64_epi64(p, 0xD8);          /* undo lane interleave */
}
#else
#define EOK_ISA "scalar"
#define VI16_LANES 1
#define VF32_LANES 1
typedef int16_t vi16;
typedef float vf32;
static inline vi16 vi16_load(const int16_t *p) { return *p; }
static inline void vi16_store(int16_t *p, vi16 v) { *p = v; }
static inline vi16 vi16_set1(int16_t x) { return x; }
static inline vi16 vi16_min(vi16 a, vi16 b) { return a < b ? a : b; }
static inline vi16 vi16_max(vi16 a, vi16 b) { return a > b ? a : b; }
static inline vf32 vf32_load(const float *p) { return *p; }
static inline void vf32_store(float *p, vf32 v) { *p = v; }
static inline vf32 vf32_set1(float x) { return x; }
static inline vf32 vf32_min(vf32 a, vf32 b) { return a < b ? a : b; }
static inline vf32 vf32_max(vf32 a, vf32 b) { return a > b ? a : b; }
static inline vf32 vf32_add(vf32 a, vf32 b) { return a + b; }
static inline vf32 vf32_sub(vf32 a, vf32 b) { return a - b; }
static inline vf32 vf32_mul(vf32 a, vf32 b) { return a * b; }
static inline vf32 vf32_fma(vf32 a, vf32 b, vf32 c) { return a * b + c; }
static inline vf32 vf32_div(vf32 a, vf32 b) { return a / b; }
static inline vf32 vf32_rcp_nr(vf32 b) { return 1.0f / b; }
static inline vf32 vf32_from_u16(const uint16_t *p) { return (float)*p; }
static inline vf32 vf32_from_i16(const int16_t *p) { return (float)*p; }
static inline vf32 vf32_nan_to_inf(vf32 v) { return v == v ? v : __builtin_inff(); }
typedef int32_t vk32;
static inline vk32 vk32_zero(void) { return 0; }
static inline vk32 vk32_count_lt(vk32 k, vf32 v, vf32 lim) { return k + (v < lim); }
static inline void vk32_store(int32_t *p, vk32 k) { *p = k; }
typedef int16_t vk16;
static inline vk16 vk16_zero(void) { return 0; }
static inline vk16 vk16_count_lt(vk16 k, vi16 v, vi16 lim) { return (vk16)(k + (v < lim)); }
static inline void vk16_store(int16_t *p, vk16 k) { *p = k; }
#endif

/* exactly 16-byte loads on every ISA, for the k-stream microbenchmark: a
 * visit of g bytes must touch g bytes, whatever the vector width */
#if defined(__ARM_NEON) || defined(__aarch64__)
typedef float32x4_t v128f;
static inline v128f v128_zero(void) { return vdupq_n_f32(0); }
static inline v128f v128_load(const void *p) { return vld1q_f32((const float *)p); }
static inline v128f v128_add(v128f a, v128f b) { return vaddq_f32(a, b); }
static inline float v128_first(v128f a) { return vgetq_lane_f32(a, 0); }
#elif defined(__SSE__)
#include <immintrin.h>
typedef __m128 v128f;
static inline v128f v128_zero(void) { return _mm_setzero_ps(); }
static inline v128f v128_load(const void *p) { return _mm_loadu_ps((const float *)p); }
static inline v128f v128_add(v128f a, v128f b) { return _mm_add_ps(a, b); }
static inline float v128_first(v128f a) { return _mm_cvtss_f32(a); }
#else
typedef struct { float x[4]; } v128f;
static inline v128f v128_zero(void) { v128f a = {{0, 0, 0, 0}}; return a; }
static inline v128f v128_load(const void *p) { v128f a; memcpy(a.x, p, 16); return a; }
static inline v128f v128_add(v128f a, v128f b) { for (int i = 0; i < 4; i++) a.x[i] += b.x[i]; return a; }
static inline float v128_first(v128f a) { return a.x[0]; }
#endif

#endif /* EOK_SIMD_H */
