/* Checks that every generated k-stream loop reads exactly the bytes it should:
 * k streams `pitch` apart, bytes [0, span) of each, nothing else. The buffer
 * holds small integers as floats, so every sum is exact and the generated
 * loop's total must equal the reference total bit for bit. Visit order is
 * not checked here (see tools/gen_kstream.py and tools/kstream_ipb.py). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../src/par.h"
#include "../src/simd.h"
#include "../src/kstream_gen.h"

int main(void) {
    const size_t span = 16384;
    const size_t pitches[3] = {32768, 32768 + 37 * 64, 32768 + 64};
    size_t n = 141 * (32768 + 64 * 64) + span + 8192;
    float *buf = eok_alloc(n);
    for (size_t i = 0; i < n / 4; i++) buf[i] = (float)(i % 7);
    int fails = 0, tested = 0;
    for (size_t t = 0; t < sizeof ks_table / sizeof ks_table[0]; t++) {
        const ks_entry *e = &ks_table[t];
        for (int q = 0; q < 3; q++) {
            const size_t pitch = pitches[q];
            v128f acc[8];
            for (int i = 0; i < 8; i++) acc[i] = v128_zero();
            e->fn((const char *)buf, span, pitch, e->pf ? 4096 : 0, acc);
            float lanes[4];
            double got = 0;
            for (int i = 0; i < 8; i++) {
                memcpy(lanes, &acc[i], 16);
                for (int l = 0; l < 4; l++) got += lanes[l];
            }
            double want = 0;
            for (int s = 0; s < e->k; s++)
                for (size_t b = 0; b < span; b += 4) want += buf[(s * pitch + b) / 4];
            tested++;
            if (got != want) {
                fprintf(stderr, "FAIL k=%d g=%d pf=%d pitch=%zu: %.0f vs %.0f\n", e->k, e->g, e->pf, pitch, got, want);
                fails++;
            }
        }
    }
    printf("{\"test\":\"kstream_check\",\"tested\":%d,\"failed\":%d,\"ok\":%s}\n", tested, fails, fails ? "false" : "true");
    return fails != 0;
}
