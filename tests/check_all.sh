#!/bin/sh
# Correctness suite: every kernel variant and layout against the NumPy
# references (exact for integer paths; see bench.c for the float rules).
#   tests/check_all.sh [BENCH] [DATA]          native
#   RUNNER=qemu-aarch64-static tests/check_all.sh build/a76/bench
# Prints one PASS/FAIL line per configuration; exits nonzero on any failure.
BENCH=${1:-build/gcc/bench}
DATA=${2:-data/w1024}
RUNNER=${RUNNER:-}
THREADS=${THREADS:-2}
QUICK=${QUICK:-0}
fails=0
n=0
# the generated k-stream loops read exactly their streams' bytes
KSC="$(dirname "$BENCH")/kstream_check"
if [ -x "$KSC" ]; then
  n=$((n + 1))
  if $RUNNER "$KSC" | grep -q '"ok":true'; then echo "PASS kstream_check"; else echo "FAIL kstream_check"; fails=$((fails + 1)); fi
fi
one() {
  n=$((n + 1))
  out=$($RUNNER "$BENCH" --data "$DATA" --threads "$THREADS" --check --runs 1 --warmup 0 \
        --min-seconds 0 "$@" 2>/dev/null)
  if echo "$out" | grep -q '"ok":true'; then
    echo "PASS $*"
  else
    echo "FAIL $*"
    fails=$((fails + 1))
  fi
}
for v in net_i16 net_f32_i16; do
  for l in pow2 pow2pf pad pf blk blkpf copyin; do one --kernel k2 --variant "$v" --layout "$l"; done
done
for v in qs_wirth qs_branchy qs_branchless net_scalar net_f32; do
  one --kernel k2 --variant "$v" --layout blk
done
for l in pow2 pad pf copyin; do one --kernel k2 --variant net_f32 --layout "$l"; done
for o in shuf25 shuf50 shuf75 shuffled sorted; do
  one --kernel k2 --variant qs_branchy --layout blk --order "$o"
  one --kernel k2 --variant qs_branchless --layout blk --order "$o"
done
one --kernel k2 --variant net_f32 --layout blk --mask synth:0.25
one --kernel k2 --variant qs_branchless --layout blk --mask synth:0.75
for v in fused_f32 fused_i16; do
  for l in pow2 pow2pf pad pf blk blkpf; do one --kernel fused --variant "$v" --layout "$l"; done
done
for l in pow2 pad pf blk; do one --kernel unfused --variant net_i16 --layout "$l"; done
if [ "$QUICK" = 0 ]; then
  for v in auto simd_div simd_rcp i16; do one --kernel k1 --variant "$v"; done
  for v in naive sep sepfused sat64; do one --kernel k3 --variant "$v" --k3 30m --radius 3; done
  for v in sep sepfused; do
    one --kernel k3 --variant "$v" --k3 30m --radius 1
    one --kernel k3 --variant "$v" --k3 10m --radius 9
  done
fi
echo "$((n - fails))/$n passed"
[ "$fails" -eq 0 ]
