#!/bin/sh
# Run the study on one board. POSIX sh; needs only the static binaries in
# build/<core>/ and the data directory. Run as root, so clocks can be pinned,
# counters read system-wide and the page cache dropped for cold runs.
#
#   sudo sh tools/run.sh                    tier 1, every cluster of this board
#   sudo sh tools/run.sh --only kstream     one section (see SECTIONS below)
#   sudo sh tools/run.sh --tier 2           tier 1 + tier 2
#   sh tools/run.sh --quick                 smoke test: one run per config
#
# Options: --data DIR  --out DIR  --tier 1|2  --only LIST  --quick
#          --pf N (prefetch distance in groups; default: results of --only tune)
#          --cluster LABEL (run one cluster, e.g. rk-a55)  --no-clock (skip pinning)
#          --thp never|always (default never; "always" runs are labelled -thpalways)
#
# SECTIONS: tune ceilings kstream knee kernels incore ladder counters dvfs e2e tier2
#
# Output: results/<cluster>-boot<id>-<time>/ with
#   system.json   static description (cores, governors, devfreq, page size, THP)
#   runs.jsonl    one line per run: {cluster, boot, freq_khz, t0, t1, section, result}
#   power.csv     board sensor samples (Pi 5 PMIC, Jetson INA3221), epoch seconds
#   notes.txt     what was set and restored
# Clocks, THP and devfreq are restored on exit.
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
DATA=$ROOT/data/w1024
OUTBASE=$ROOT/results
TIER=1
ONLY=""
QUICK=0
PF=""
CLUSTER_ONLY=""
CLOCK=1
THP=never
while [ $# -gt 0 ]; do
  case $1 in
    --data) DATA=$2; shift ;;
    --out) OUTBASE=$2; shift ;;
    --tier) TIER=$2; shift ;;
    --only) ONLY=$2; shift ;;
    --quick) QUICK=1 ;;
    --pf) PF=$2; shift ;;
    --cluster) CLUSTER_ONLY=$2; shift ;;
    --no-clock) CLOCK=0 ;;
    --thp) THP=$2; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done

want() {   # want SECTION: is this section selected?
  if [ -z "$ONLY" ]; then
    [ "$1" != tier2 ] || [ "$TIER" -ge 2 ]
    return
  fi
  case ",$ONLY," in *",$1,"*) return 0 ;; esac
  return 1
}

if [ "$QUICK" = 1 ]; then RUNS=1; WARM=0; MINS=0; KREPS=1; KMIN=0; KMB=64
else RUNS=10; WARM=2; MINS=1; KREPS=5; KMIN=0.5; KMB=512; fi

BOOT=$(cut -c1-8 /proc/sys/kernel/random/boot_id 2>/dev/null || echo noboot)
MODEL=$( { tr -d '\0' < /proc/device-tree/model; } 2>/dev/null || hostname)
case $MODEL in
  *"Raspberry Pi 5"*) BOARD=pi5 ;;
  *"Orange Pi 5"*|*RK3588*|*rk3588*) BOARD=rk ;;
  *"Jetson Nano"*|*"jetson-nano"*|*"NVIDIA Jetson"*) BOARD=nano ;;
  *) BOARD=$(hostname | tr -c 'a-zA-Z0-9\n' '-') ;;
esac
STAMP=$(date +%Y%m%d-%H%M%S)
IS_ROOT=0
[ "$(id -u)" = 0 ] && IS_ROOT=1

# ------------------------------------------------------------ clusters
# "label core cpus" lines from the CPU part numbers in /proc/cpuinfo
clusters() {
  awk -F: '
    /^processor/ { gsub(/ /, "", $2); cpu = $2 }
    /^CPU part/  { gsub(/ /, "", $2); part[cpu] = $2 }
    END {
      for (c = 0; c in part || c < 64; c++) if (c in part) {
        p = part[c]
        core = (p == "0xd0b") ? "a76" : (p == "0xd05") ? "a55" : (p == "0xd07") ? "a57" : "arm" p
        if (!(core in cpus)) { cpus[core] = c; order[n++] = core } else cpus[core] = cpus[core] "," c
      }
      for (i = 0; i < n; i++) print order[i], cpus[order[i]]
    }' /proc/cpuinfo
}
CLIST=$(clusters)
if [ -z "$CLIST" ]; then                       # x86 dev host: one cluster, native build
  NC=$(getconf _NPROCESSORS_ONLN)
  CLIST="x86 $(seq -s, 0 $((NC - 1)))"
fi

bin_for() {   # bin_for CORE TOOL
  case $1 in
    a76|a55|a57) echo "$ROOT/build/$1/$2" ;;
    *) for d in "$ROOT"/build/gcc "$ROOT"/build/cc "$ROOT"/build/clang; do
         [ -x "$d/$2" ] && { echo "$d/$2"; return; }
       done
       echo "$ROOT/build/gcc/$2" ;;
  esac
}

pool_kb() {   # half of a core's L2 (A57: half of its share of the 2 MB L2)
  case $1 in a76) echo 256 ;; a55) echo 64 ;; a57) echo 256 ;; *) echo 512 ;; esac
}

# counter groups (sysfs names; unavailable events are reported and skipped)
G_BRANCH="cpu_cycles,inst_retired,br_retired,br_mis_pred_retired,br_mis_pred,br_pred"
G_CACHE="cpu_cycles,l1d_cache_refill,l2d_cache_refill,l3d_cache_refill,l2d_cache_wb,l3d_cache_wb"
G_TLB="cpu_cycles,l1d_tlb_refill,dtlb_walk,l2d_tlb_refill"
if [ -d /sys/bus/event_source/devices/rockchip_ddr ]; then
  G_CACHE="$G_CACHE,rockchip_ddr/read-bytes,rockchip_ddr/write-bytes,rockchip_ddr/cycles"
fi

# ------------------------------------------------------------ clocks
NOTES=""
note() { NOTES="$NOTES$*
"; echo "$*" >&2; }
SAVED=""
save_file() {   # remember a sysfs value once, to restore on exit
  [ -w "$1" ] || return 0
  case "$SAVED" in *"|$1="*) return 0 ;; esac
  v=$(cat "$1")
  case $v in *"["*"]"*) v=$(echo "$v" | sed 's/.*\[\([^]]*\)\].*/\1/') ;; esac   # THP: "always [madvise] never"
  SAVED="$SAVED|$1=$v"
}
restore_all() {
  echo "$SAVED" | tr '|' '\n' | while IFS='=' read -r f v; do
    [ -n "$f" ] && [ -w "$f" ] && printf '%s' "$v" > "$f" 2>/dev/null
  done
  [ -n "${PWRPID:-}" ] && kill "$PWRPID" 2>/dev/null
  [ -n "${OUT:-}" ] && [ -d "${OUT:-}" ] && printf '%s' "$NOTES" > "$OUT/notes.txt"
}
trap restore_all EXIT
trap 'restore_all; trap - EXIT; exit 130' INT TERM

policy_of() { readlink -f "/sys/devices/system/cpu/cpu$1/cpufreq" 2>/dev/null; }
policies_of() {  # unique policy dirs for a cpu list
  echo "$1" | tr ',' '\n' | while read -r c; do policy_of "$c"; done | sort -u
}
all_policies() { ls -d /sys/devices/system/cpu/cpufreq/policy* 2>/dev/null; }
freqs_of() {     # available frequencies of a policy, ascending
  if [ -r "$1/scaling_available_frequencies" ]; then tr ' ' '\n' < "$1/scaling_available_frequencies" | grep . | sort -n
  else cat "$1/cpuinfo_min_freq" "$1/cpuinfo_max_freq"; fi
}
set_freq() {     # set_freq POLICY KHZ: pin a policy to one frequency
  p=$1; f=$2
  [ "$IS_ROOT" = 1 ] && [ "$CLOCK" = 1 ] && [ -d "$p" ] || return 0
  save_file "$p/scaling_governor"; save_file "$p/scaling_min_freq"; save_file "$p/scaling_max_freq"
  echo performance > "$p/scaling_governor" 2>/dev/null
  lo=$(freqs_of "$p" | head -1)
  echo "$lo" > "$p/scaling_min_freq" 2>/dev/null
  echo "$f" > "$p/scaling_max_freq" 2>/dev/null
  echo "$f" > "$p/scaling_min_freq" 2>/dev/null
}
f_hi() { cat "$1/cpuinfo_max_freq" 2>/dev/null || echo 0; }
f_lo() {         # lowest available frequency >= f_hi / 2.5
  hi=$(f_hi "$1")
  freqs_of "$1" | awk -v h="$hi" '$1 >= h / 2.5 { print; exit }'
}
pin_board() {    # fixed memory clock, no THP; board-specific power modes
  [ "$IS_ROOT" = 1 ] && [ "$CLOCK" = 1 ] || { note "clocks not pinned (not root or --no-clock)"; return; }
  t=/sys/kernel/mm/transparent_hugepage/enabled
  save_file $t; echo "$THP" > $t 2>/dev/null && note "THP: $THP"
  for d in /sys/class/devfreq/*; do
    [ -d "$d" ] || continue
    case $(basename "$d") in
      *dmc*|*emc*|*ddr*) save_file "$d/governor"; echo performance > "$d/governor" 2>/dev/null &&
                         note "devfreq $(basename "$d"): performance at $(cat "$d/cur_freq" 2>/dev/null)" ;;
    esac
  done
  if [ "$BOARD" = nano ]; then
    command -v nvpmodel >/dev/null && nvpmodel -m 0 >/dev/null 2>&1 && note "nvpmodel -m 0"
    command -v jetson_clocks >/dev/null && jetson_clocks >/dev/null 2>&1 && note "jetson_clocks (restore with a reboot)"
  fi
}
cluster_clock() {  # cluster_clock CPUS hi|lo: pin the cluster; others to their max, idle
  for p in $(all_policies); do
    mine=0
    for q in $(policies_of "$1"); do [ "$p" = "$q" ] && mine=1; done
    if [ $mine = 1 ]; then
      if [ "$2" = lo ]; then set_freq "$p" "$(f_lo "$p")"; else set_freq "$p" "$(f_hi "$p")"; fi
    else
      set_freq "$p" "$(f_hi "$p")"
    fi
  done
  CUR_KHZ=$(for q in $(policies_of "$1"); do cat "$q/scaling_cur_freq" 2>/dev/null; done | head -1)
  CUR_KHZ=${CUR_KHZ:-0}
}

# ------------------------------------------------------------ power log
power_start() {
  if command -v vcgencmd >/dev/null 2>&1 && vcgencmd pmic_read_adc >/dev/null 2>&1; then
    ( while :; do
        t=$(date +%s.%N)
        vcgencmd pmic_read_adc | awk -v t="$t" -F'[ =]+' '
          /current/ { split($0, a, "="); sub(/A/, "", a[2]); name=$2; sub(/_A$/, "", name); I[name]=a[2] }
          /volt/    { split($0, a, "="); sub(/V/, "", a[2]); name=$2; sub(/_V$/, "", name); V[name]=a[2] }
          END { w = 0; for (k in I) if (k in V) w += I[k] * V[k]; printf "%s,pmic_sum_w,%.4f\n", t, w }'
        sleep 0.2
      done > "$OUT/power.csv" ) &
    PWRPID=$!
    note "power: Pi 5 PMIC rail sum every 0.2 s"
  elif command -v tegrastats >/dev/null 2>&1; then
    ( tegrastats --interval 200 | while read -r l; do
        w=$(echo "$l" | sed -n 's/.*POM_5V_IN \([0-9]*\)\/.*/\1/p')
        echo "$(date +%s.%N),pom_5v_in_w,$(awk -v m="${w:-0}" 'BEGIN{print m/1000}')"
      done > "$OUT/power.csv" ) &
    PWRPID=$!
    note "power: Jetson INA3221 POM_5V_IN every 0.2 s"
  else
    note "power: no board sensor; use the external USB-C meter log (align by epoch time)"
  fi
}

# ------------------------------------------------------------ runner
SECTION=""
run() {          # run TOOL ARGS...: one measurement, wrapped with times
  tool=$1; shift
  t0=$(date +%s.%N)
  res=$("$tool" "$@" 2>>"$OUT/stderr.txt")
  rc=$?
  t1=$(date +%s.%N)
  [ -n "$res" ] || res=null
  echo "$res" | grep -v '^{' >> "$OUT/stderr.txt"
  echo "$res" | grep '^{' | while read -r line; do
    printf '{"cluster":"%s","boot":"%s","section":"%s","freq_khz":%s,"rc":%s,"t0":%s,"t1":%s,"result":%s}\n' \
      "$LABEL" "$BOOT" "$SECTION" "${CUR_KHZ:-0}" "$rc" "$t0" "$t1" "$line" >> "$OUT/runs.jsonl"
  done
  [ $rc = 0 ] || echo "  rc=$rc: $tool $*" >&2
}
idle() {         # idle SECONDS: an idle-power window in the log
  t0=$(date +%s.%N); sleep "$1"; t1=$(date +%s.%N)
  printf '{"cluster":"%s","boot":"%s","section":"idle","freq_khz":%s,"rc":0,"t0":%s,"t1":%s,"result":null}\n' \
    "$LABEL" "$BOOT" "${CUR_KHZ:-0}" "$t0" "$t1" >> "$OUT/runs.jsonl"
}

LAYOUTS="pow2 pow2pf pad pf blk blkpf"
ORDERS="real shuf25 shuf50 shuf75 shuffled sorted"
LADDER="qs_wirth qs_branchy qs_branchless net_scalar net_f32"

kernels() {      # kernels THREADS [EXTRA...]: the tier-1 kernel set
  th=$1; shift
  for l in $LAYOUTS; do
    run "$BENCH" --data "$DATA" --kernel k2 --variant net_i16 --layout "$l" $COMMON --threads "$th" "$@"
    run "$BENCH" --data "$DATA" --kernel fused --variant fused_i16 --layout "$l" $COMMON --threads "$th" "$@"
  done
  run "$BENCH" --data "$DATA" --kernel unfused --variant net_i16 --layout blk $COMMON --threads "$th" "$@"
  run "$BENCH" --data "$DATA" --kernel k2 --variant net_f32_i16 --layout blk $COMMON --threads "$th" "$@"
}
kstream_points() {  # kstream_points THREADS: the tier-1 factorial (EXTRA_EV adds events)
  th=$1
  for kg in "47 16,64" "141 16,64,128"; do
    k=${kg%% *}; g=${kg#* }
    run "$CEIL" --tests kstream --threads "$th" --cpus "$CPUS" --k "$k" --g "$g" --pitch pow2,pad \
        --pfd "0,$PFB" --reps "$KREPS" --min-seconds "$KMIN" --kmb "$KMB" ${EXTRA_EV:-}
  done
}

# ------------------------------------------------------------ per cluster
# (a for loop, not a pipe, so the saved clock state stays in this shell)
OLDIFS=$IFS
IFS='
'
for CL in $CLIST; do
  IFS=$OLDIFS
  CORE=${CL%% *}; CPUS=${CL#* }
  [ -n "$CORE" ] || continue
  LABEL="$BOARD-$CORE"
  [ -z "$CLUSTER_ONLY" ] || [ "$CLUSTER_ONLY" = "$LABEL" ] || continue
  [ "$THP" = never ] || LABEL="$LABEL-thp$THP"
  BENCH=$(bin_for "$CORE" bench); CEIL=$(bin_for "$CORE" ceilings); E2E=$(bin_for "$CORE" e2e)
  [ -x "$BENCH" ] || { echo "no $BENCH (run make cross on the dev machine)" >&2; continue; }
  NT=$(echo "$CPUS" | tr ',' '\n' | wc -l | tr -d ' ')
  OUT="$OUTBASE/$LABEL-boot$BOOT-$STAMP"
  mkdir -p "$OUT"
  echo "== $LABEL: cpus $CPUS, binaries $(dirname "$BENCH"), results $OUT" >&2
  "$BENCH" --kernel sysinfo > "$OUT/system.json"
  [ -f "$(dirname "$BENCH")/vectorize.txt" ] && cp "$(dirname "$BENCH")/vectorize.txt" "$OUT/"
  {
    echo "model: $MODEL"; uname -a; echo "page_size: $(getconf PAGESIZE)"
    cat /sys/kernel/mm/transparent_hugepage/enabled 2>/dev/null
    ls /sys/bus/event_source/devices 2>/dev/null | tr '\n' ' '; echo
    findmnt -T "$DATA" 2>/dev/null; lsblk -o NAME,MODEL,TRAN,ROTA,SIZE 2>/dev/null
  } > "$OUT/platform.txt"
  pin_board
  cluster_clock "$CPUS" hi
  PWRPID=""
  power_start
  POOL=$(pool_kb "$CORE")
  PFG=${PF:-$(cat "$OUTBASE/pf-$LABEL.txt" 2>/dev/null || echo 4)}
  PFB=$((PFG * 128))                        # int16 group = 128 B per date
  COMMON="--cpus $CPUS --runs $RUNS --warmup $WARM --min-seconds $MINS --pf $PFG"
  echo "prefetch distance: $PFG groups ($PFB B)" >> "$OUT/platform.txt"

  if want tune; then SECTION=tune
    best=4; bestt=999
    for p in 1 2 4 8 16; do
      run "$BENCH" --data "$DATA" --kernel k2 --variant net_i16 --layout pf --pf "$p" --cpus "$CPUS" \
          --threads "$NT" --runs 3 --warmup 1 --min-seconds "$MINS"
      t=$(tail -1 "$OUT/runs.jsonl" | sed -n 's/.*"t_med":\([0-9.e-]*\).*/\1/p')
      if [ -n "$t" ] && awk -v a="$t" -v b="$bestt" 'BEGIN{exit !(a < b)}'; then best=$p; bestt=$t; fi
    done
    echo "$best" > "$OUTBASE/pf-$LABEL.txt"
    note "prefetch distance tuned: $best groups"
    PFG=$best; PFB=$((PFG * 128)); COMMON="--cpus $CPUS --runs $RUNS --warmup $WARM --min-seconds $MINS --pf $PFG"
  fi

  if want ceilings; then SECTION=ceilings
    if [ "$QUICK" = 1 ]; then idle 2; else idle 30; fi
    for th in 1 "$NT"; do
      run "$CEIL" --threads "$th" --cpus "$CPUS" --reps "$KREPS" --min-seconds "$KMIN" \
          --tests read,read16,copy,triad,fma,add_f32,minmax_f32,minmax_i16,minmax_scalar,div_f32,branch
    done
    run "$CEIL" --threads 1 --cpus "$CPUS" --tests branch --events "$G_BRANCH" --reps 3
    for th in 1 "$NT"; do                       # refill calibration on STREAM-like reads
      run "$CEIL" --tests kstream --threads "$th" --cpus "$CPUS" --k 1 --g 64 --pitch pad \
          --reps 3 --min-seconds "$KMIN" --kmb "$KMB" --events "$G_CACHE"
    done
  fi

  if want kstream; then SECTION=kstream
    for th in 1 "$NT"; do
      run "$CEIL" --tests kstream --threads "$th" --cpus "$CPUS" --k 1,2,4,8,16,24,32,47,64,96,141 \
          --g 16 --pitch pad --reps "$KREPS" --min-seconds "$KMIN" --kmb "$KMB"
      EXTRA_EV=""; kstream_points "$th"
      for g in "$G_CACHE" "$G_TLB"; do EXTRA_EV="--events $g"; KREPS_SAVE=$KREPS; KREPS=3
        kstream_points "$th"; KREPS=$KREPS_SAVE; done
      EXTRA_EV=""
    done
  fi

  if want knee; then SECTION=knee
    run "$CEIL" --tests kstream --threads 1 --cpus "$CPUS" --k 1,2,4,8,12,16,24,32,47,64,96,141 --g 16 \
        --pitch pow2,pad --reps 3 --min-seconds "$KMIN" --kmb "$KMB" --events "$G_CACHE"
  fi

  if want kernels; then SECTION=kernels
    for th in 1 "$NT"; do kernels "$th"; done
  fi

  if want incore; then SECTION=incore
    for th in 1 "$NT"; do
      for v in net_i16 net_f32_i16; do
        run "$BENCH" --data "$DATA" --kernel k2 --variant "$v" --incore "$POOL" $COMMON --threads "$th"
      done
      run "$BENCH" --data "$DATA" --kernel fused --variant fused_i16 --incore "$POOL" $COMMON --threads "$th"
    done
    for v in $LADDER; do
      run "$BENCH" --data "$DATA" --kernel k2 --variant "$v" --incore "$POOL" $COMMON --threads 1 --events "$G_BRANCH"
    done
  fi

  if want ladder; then SECTION=ladder
    case $CORE in a76|x86) ladder_ok=1 ;; *) ladder_ok=0 ;; esac
    if [ $ladder_ok = 1 ] || [ "$TIER" -ge 2 ]; then
      for v in $LADDER; do
        for o in $ORDERS; do
          run "$BENCH" --data "$DATA" --kernel k2 --variant "$v" --layout blk --order "$o" $COMMON --threads 1
          run "$BENCH" --data "$DATA" --kernel k2 --variant "$v" --layout blk --order "$o" --cpus "$CPUS" \
              --threads 1 --runs 3 --warmup 1 --min-seconds "$MINS" --events "$G_BRANCH"
        done
      done
    fi
  fi

  if want counters; then SECTION=counters
    for th in 1 "$NT"; do
      for g in "$G_BRANCH" "$G_CACHE" "$G_TLB"; do
        for l in $LAYOUTS; do
          run "$BENCH" --data "$DATA" --kernel k2 --variant net_i16 --layout "$l" --cpus "$CPUS" --threads "$th" \
              --runs 3 --warmup 1 --min-seconds "$MINS" --pf "$PFG" --events "$g"
          run "$BENCH" --data "$DATA" --kernel fused --variant fused_i16 --layout "$l" --cpus "$CPUS" --threads "$th" \
              --runs 3 --warmup 1 --min-seconds "$MINS" --pf "$PFG" --events "$g"
        done
        run "$BENCH" --data "$DATA" --kernel unfused --variant net_i16 --layout blk --cpus "$CPUS" --threads "$th" \
            --runs 3 --warmup 1 --min-seconds "$MINS" --events "$g"
      done
    done
  fi

  if want dvfs; then SECTION=dvfs
    cluster_clock "$CPUS" lo
    note "DVFS low point: $CUR_KHZ kHz"
    for th in 1 "$NT"; do
      run "$CEIL" --threads "$th" --cpus "$CPUS" --reps "$KREPS" --min-seconds "$KMIN" --tests read,read16,minmax_i16,minmax_f32,div_f32
      EXTRA_EV=""; kstream_points "$th"
      kernels "$th"
      for v in net_i16 net_f32_i16; do
        run "$BENCH" --data "$DATA" --kernel k2 --variant "$v" --incore "$POOL" $COMMON --threads "$th"
      done
      run "$BENCH" --data "$DATA" --kernel fused --variant fused_i16 --incore "$POOL" $COMMON --threads "$th"
    done
    for d in /sys/class/devfreq/*; do [ -r "$d/cur_freq" ] && note "devfreq $(basename "$d") at f_lo: $(cat "$d/cur_freq")"; done
    cluster_clock "$CPUS" hi
  fi

  if want e2e && [ -x "$E2E" ] && [ -d "$DATA/cog" ]; then SECTION=e2e
    if [ "$BOARD" = pi5 ] || [ "$TIER" -ge 2 ] || [ -n "$ONLY" ]; then
      for m in separate fused; do
        for d in libdeflate zlib; do
          run "$E2E" --data "$DATA" --decoder "$d" --mode "$m" --threads "$NT" --cpus "$CPUS" --runs "$RUNS"
        done
      done
      if [ "$IS_ROOT" = 1 ]; then SECTION=e2e_cold
        i=0
        while [ $i -lt 5 ]; do
          sync; echo 3 > /proc/sys/vm/drop_caches
          run "$E2E" --data "$DATA" --decoder libdeflate --mode separate --threads "$NT" --cpus "$CPUS" --runs 1
          i=$((i + 1))
        done
      fi
    fi
  fi

  if want tier2; then SECTION=tier2
    for th in 1 "$NT"; do
      run "$CEIL" --tests kstream --threads "$th" --cpus "$CPUS" --k 1,2,4,8,16,24,32,47,64,96,141 \
          --g 16,1024 --pitch pow2 --reps "$KREPS" --min-seconds "$KMIN" --kmb "$KMB"
      for l in pow2 pad pf blk copyin; do
        run "$BENCH" --data "$DATA" --kernel k2 --variant net_f32 --layout "$l" $COMMON --threads "$th"
      done
      run "$BENCH" --data "$DATA" --kernel k2 --variant net_i16 --layout copyin $COMMON --threads "$th"
      for v in auto simd_div simd_rcp i16; do
        run "$BENCH" --data "$DATA" --kernel k1 --variant "$v" $COMMON --threads "$th"
      done
      for a in "naive 30m 3" "sep 30m 3" "sepfused 30m 3" "sep 10m 9" "sepfused 10m 9"; do
        set -- $a
        run "$BENCH" --data "$DATA" --kernel k3 --variant "$1" --k3 "$2" --radius "$3" $COMMON --threads "$th"
      done
    done
    for f in 0.1 0.25 0.5 0.75 0.95; do
      for v in qs_branchy qs_branchless net_f32; do
        run "$BENCH" --data "$DATA" --kernel k2 --variant "$v" --layout blk --mask "synth:$f" $COMMON --threads 1
      done
    done
  fi

  [ -n "$PWRPID" ] && kill "$PWRPID" 2>/dev/null
  printf '%s' "$NOTES" > "$OUT/notes.txt"
  echo "== $LABEL done: $(wc -l < "$OUT/runs.jsonl" 2>/dev/null || echo 0) runs" >&2
  IFS='
'
done
IFS=$OLDIFS
