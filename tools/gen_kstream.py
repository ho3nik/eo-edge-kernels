#!/usr/bin/env python3
"""Generate the k-stream visit loops: one straight-line function per (k, g,
prefetch) in the design's k list.

Every function has the same shape, so instructions per byte stay nearly
constant across k:
  - one iteration covers `U` lines of every stream (L bytes per stream),
    with U chosen so an iteration issues at least 64 loads;
  - inside an iteration, round r visits streams 0..k-1 at offset r*g, each
    visit being g/16 16-byte loads through one running pointer
    (load, add into one of 8 accumulators, pointer += pitch);
  - an empty asm at the start of each round keeps the compiler from merging
    rounds (which would turn 16-byte visits into 64-byte ones) or from
    precomputing one pointer per stream;
  - with prefetch, each stream gets one prefetch per line, `pfd` bytes ahead,
    issued before the first round of that line.
The per-iteration overhead (loop counter, compare, branch, pointer reset) is
the only part that is not per load, and it is amortized over >= 64 loads.
tools/kstream_ipb.py measures the resulting instructions per byte from the
disassembly of each build.

usage: gen_kstream.py > src/kstream_gen.h      (also: --meta for JSON)
"""
import json
import sys

KLIST = [1, 2, 4, 8, 12, 16, 24, 32, 47, 64, 96, 141]
GLIST = [16, 64, 128]


def shape(k, g):
    L = max(64, g)                          # bytes per stream covered by one line-step
    loads_per_line = L // 16
    U = 1
    while k * U * loads_per_line < 64:      # at least 64 loads per iteration
        U *= 2
    return L, U


SMALL_K = 8   # up to this k, one pointer per stream advancing by g (no per-round reset)


def gen_small(out, k, g, pf, L, U):
    """k <= SMALL_K: stream i has its own pointer q_i, stepped by g after each
    visit, so a visit costs the same instructions as at large k minus the
    per-round pointer reset"""
    rounds_per_line = L // g
    # the step is a register value, as `pitch` is at large k, so no ISA folds it
    # into a post-indexed load (AArch64 would, making small k cheaper per byte)
    out.append(f"        size_t gs = {g}; KS_ROUND(gs);")
    out.append("        " + " ".join(f"const char *q{i} = base + off + {i} * pitch;" for i in range(k)))
    out.append("        " + " ".join(f"KS_ROUND(q{i});" for i in range(k)))
    acc_i = 0
    for u in range(U):
        for r in range(rounds_per_line):
            if pf and r == 0:
                for line in range(L // 64):
                    out.append("        " + " ".join(f"__builtin_prefetch(q{i} + pfd + {64 * line}, 0, 3);" for i in range(k)))
            stmts = []
            for i in range(k):
                if g == 16:
                    stmts.append(f"KS_W16(q{i}, a{acc_i % 8});")
                elif g == 64:
                    stmts.append(f"KS_W64_{'A' if acc_i % 2 == 0 else 'B'}(q{i});")
                else:
                    stmts.append(f"KS_W128(q{i});")
                acc_i += 1
            out.append("        " + " ".join(stmts))
    out.append("    }")
    out.append("    acc[0] = a0; acc[1] = a1; acc[2] = a2; acc[3] = a3; acc[4] = a4; acc[5] = a5; acc[6] = a6; acc[7] = a7;")
    out.append("}")
    return "\n".join(out)


def fn_name(k, g, pf):
    return f"ks_k{k}_g{g}_pf{pf}"


def gen_fn(k, g, pf):
    L, U = shape(k, g)
    rounds_per_line = L // g
    out = []
    out.append(f"static __attribute__((noinline)) void {fn_name(k, g, pf)}(const char *base, size_t span, size_t pitch, size_t pfd, v128f *acc) {{")
    out.append("    v128f a0 = acc[0], a1 = acc[1], a2 = acc[2], a3 = acc[3], a4 = acc[4], a5 = acc[5], a6 = acc[6], a7 = acc[7];")
    if not pf:
        out.append("    (void)pfd;")
    out.append(f"    for (size_t off = 0; off + {U * L} <= span; off += {U * L}) {{")
    if k <= SMALL_K:
        return gen_small(out, k, g, pf, L, U)
    out.append("        const char *p;")
    acc_i = 0
    for u in range(U):
        for r in range(rounds_per_line):
            o = u * L + r * g
            if pf and r == 0:
                for line in range(L // 64):
                    out.append(f"        p = base + off + {o + 64 * line} + pfd; KS_ROUND(p);")
                    out.append("        " + " ".join("KS_PF;" for _ in range(k)))
            out.append(f"        p = base + off + {o}; KS_ROUND(p);")
            stmts = []
            for i in range(k):
                if g == 16:
                    stmts.append(f"KS_V16(a{acc_i % 8});")
                    acc_i += 1
                elif g == 64:
                    stmts.append(f"KS_V64({'A' if acc_i % 2 == 0 else 'B'});")
                    acc_i += 1
                else:
                    stmts.append("KS_V128;")
            # wrap long lines
            for j in range(0, len(stmts), 12):
                out.append("        " + " ".join(stmts[j:j + 12]))
    out.append("    }")
    out.append("    acc[0] = a0; acc[1] = a1; acc[2] = a2; acc[3] = a3; acc[4] = a4; acc[5] = a5; acc[6] = a6; acc[7] = a7;")
    out.append("}")
    return "\n".join(out)


def meta():
    m = {}
    for k in KLIST:
        for g in GLIST:
            L, U = shape(k, g)
            for pf in (0, 1):
                m[fn_name(k, g, pf)] = {"k": k, "g": g, "pf": pf, "bytes_per_iter": k * U * L,
                                        "loads_per_iter": k * U * L // 16, "lines_per_stream": U * L // 64}
    return m


def main():
    if "--meta" in sys.argv:
        json.dump(meta(), sys.stdout, indent=1)
        return
    print("/* generated by tools/gen_kstream.py; do not edit */")
    print("#ifndef EOK_KSTREAM_GEN_H\n#define EOK_KSTREAM_GEN_H")
    print("/* VR: the asm constraint for a vector register on this ISA */")
    print("#if defined(__aarch64__)\n#define VR \"+w\"\n#elif defined(__x86_64__) || defined(__i386__)\n#define VR \"+x\"\n#else\n#define VR \"+m\"\n#endif")
    print("/* after each visit: step the running pointer, and pass it and the\n"
          " * accumulators the visit wrote through an empty asm, so the compiler issues\n"
          " * every load before the next pointer step and cannot precompute pointers */")
    print('#define KS_NEXT1(a) p += pitch; __asm__ volatile("" : "+r"(p), VR(a))')
    print('#define KS_NEXT4(a, b, c, d) p += pitch; __asm__ volatile("" : "+r"(p), VR(a), VR(b), VR(c), VR(d))')
    print('#define KS_NEXT8 p += pitch; __asm__ volatile("" : "+r"(p), VR(a0), VR(a1), VR(a2), VR(a3), VR(a4), VR(a5), VR(a6), VR(a7))')
    print("#define KS_V16(a) a = v128_add(a, v128_load(p)); KS_NEXT1(a);")
    print('#define KS_W16(q, a) a = v128_add(a, v128_load(q)); q += gs; __asm__ volatile("" : "+r"(q), VR(a));')
    print("#define KS_W64_A(q) a0 = v128_add(a0, v128_load(q)); a1 = v128_add(a1, v128_load(q + 16)); "
          "a2 = v128_add(a2, v128_load(q + 32)); a3 = v128_add(a3, v128_load(q + 48)); q += gs; "
          '__asm__ volatile("" : "+r"(q), VR(a0), VR(a1), VR(a2), VR(a3));')
    print("#define KS_W64_B(q) a4 = v128_add(a4, v128_load(q)); a5 = v128_add(a5, v128_load(q + 16)); "
          "a6 = v128_add(a6, v128_load(q + 32)); a7 = v128_add(a7, v128_load(q + 48)); q += gs; "
          '__asm__ volatile("" : "+r"(q), VR(a4), VR(a5), VR(a6), VR(a7));')
    print("#define KS_W128(q) a0 = v128_add(a0, v128_load(q)); a1 = v128_add(a1, v128_load(q + 16)); "
          "a2 = v128_add(a2, v128_load(q + 32)); a3 = v128_add(a3, v128_load(q + 48)); "
          "a4 = v128_add(a4, v128_load(q + 64)); a5 = v128_add(a5, v128_load(q + 80)); "
          "a6 = v128_add(a6, v128_load(q + 96)); a7 = v128_add(a7, v128_load(q + 112)); q += gs; "
          '__asm__ volatile("" : "+r"(q), VR(a0), VR(a1), VR(a2), VR(a3), VR(a4), VR(a5), VR(a6), VR(a7));')
    print("#define KS_V64(h) KS_V64_##h")
    print("#define KS_V64_A a0 = v128_add(a0, v128_load(p)); a1 = v128_add(a1, v128_load(p + 16)); "
          "a2 = v128_add(a2, v128_load(p + 32)); a3 = v128_add(a3, v128_load(p + 48)); KS_NEXT4(a0, a1, a2, a3);")
    print("#define KS_V64_B a4 = v128_add(a4, v128_load(p)); a5 = v128_add(a5, v128_load(p + 16)); "
          "a6 = v128_add(a6, v128_load(p + 32)); a7 = v128_add(a7, v128_load(p + 48)); KS_NEXT4(a4, a5, a6, a7);")
    print("#define KS_V128 a0 = v128_add(a0, v128_load(p)); a1 = v128_add(a1, v128_load(p + 16)); "
          "a2 = v128_add(a2, v128_load(p + 32)); a3 = v128_add(a3, v128_load(p + 48)); "
          "a4 = v128_add(a4, v128_load(p + 64)); a5 = v128_add(a5, v128_load(p + 80)); "
          "a6 = v128_add(a6, v128_load(p + 96)); a7 = v128_add(a7, v128_load(p + 112)); KS_NEXT8;")
    print('#define KS_PF __builtin_prefetch(p, 0, 3); p += pitch; __asm__ volatile("" : "+r"(p) :: "memory");')
    print("/* start of a round: hide p's value from the optimizer and fence memory\n"
          " * accesses, so the compiler keeps the round order and the running pointer\n"
          " * (it would otherwise merge rounds into 64-byte visits per stream and\n"
          " * keep one precomputed pointer per stream, spilling them at large k) */")
    print('#define KS_ROUND(p) __asm__ volatile("" : "+r"(p) :: "memory")')
    print("typedef void (*ks_fn)(const char *, size_t, size_t, size_t, v128f *);")
    for k in KLIST:
        for g in GLIST:
            for pf in (0, 1):
                print(gen_fn(k, g, pf))
    print("typedef struct { int k, g, pf; size_t step; ks_fn fn; } ks_entry;")
    print("static const ks_entry ks_table[] = {")
    for k in KLIST:
        for g in GLIST:
            L, U = shape(k, g)
            for pf in (0, 1):
                print(f"    {{{k}, {g}, {pf}, {U * L}, {fn_name(k, g, pf)}}},")
    print("};")
    print("/* the generated loop for (k, g, pf), or NULL; *step = bytes per stream per iteration */")
    print("static inline ks_fn ks_lookup(int k, int g, int pf, size_t *step) {")
    print("    for (size_t i = 0; i < sizeof ks_table / sizeof ks_table[0]; i++)")
    print("        if (ks_table[i].k == k && ks_table[i].g == g && ks_table[i].pf == pf) {")
    print("            *step = ks_table[i].step;")
    print("            return ks_table[i].fn;")
    print("        }")
    print("    return NULL;")
    print("}")
    print("#endif")


if __name__ == "__main__":
    main()
