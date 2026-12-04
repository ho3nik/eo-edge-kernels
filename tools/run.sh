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
#          --pf N (prefetch distance in groups; default: the value stored by --only tune)
#          --cluster LABEL (run one cluster, e.g. rk-a55)  --no-clock (skip pinning)
#          --thp never|always (default never; "always" runs are labelled -thpalways)
#          --state NAME (DESIGN §2f: the allocator state, recorded in every run line and
#                        in the directory name; also saves /proc files before each process)
#
# SECTIONS: check ceilings kstream knee pads pad2048 framebench phys kernels incore ladder counters dvfs e2e tier2,
#           and tune, which runs only when named (--only tune): it stores the prefetch
#           distance in results/pf-<cluster>.txt for every later run, as the design
#           tunes it once per platform-cluster.
#           The DESIGN §2f sections also run only when named; tools/run_v64.sh runs them:
#           fmap (experiments 1 and 3: frame maps of the read test), fmapcnt (their counters),
#           kstack, kstackcnt (experiment 4: which kernel buffer carries the gain),
#           place (experiment 5: hand-placed frames), calib (experiment 6: counter calibration).
#
# Replication: every k-stream point runs in KPROC separate processes (8) and
# every kernel configuration in NPROC processes (5), in a fresh random order
# each time. Repetitions inside one process share its page allocation, so the
# analysis resamples processes, not repetitions.
#
# Labels: <board>-<core>, plus -p4k on a Pi 5 booted with 4 KB pages and
# -thpalways with --thp always, so those runs never pool with the defaults.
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
STATE=""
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
    --state) STATE=$2; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done

want() {   # want SECTION: is this section selected?
  if [ -z "$ONLY" ]; then
    case $1 in tune|fmap|fmapcnt|kstack|kstackcnt|place|calib) return 1 ;; esac
    [ "$1" != tier2 ] || [ "$TIER" -ge 2 ]
    return
  fi
  case ",$ONLY," in *",$1,"*) return 0 ;; esac
  return 1
}

if [ "$QUICK" = 1 ]; then RUNS=1; WARM=0; MINS=0; KREPS=1; KMIN=0; KMB=64; KPROC=1; NPROC=1
else RUNS=2; WARM=2; MINS=1; KREPS=2; KMIN=0.5; KMB=0; KPROC=8; NPROC=5; fi
# KMB=0: max(512 MiB, 4 x LLC). RUNS and KREPS are per process: 5 x 2 timed
# runs per kernel configuration, 8 x 2 repetitions per k-stream point.
PAGE=$(getconf PAGESIZE 2>/dev/null || echo 4096)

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
# no core PMU (for example a VM): counter passes are skipped
if ls /sys/bus/event_source/devices/ 2>/dev/null | grep -q -E '^(cpu|cpu_core|cpu_atom|armv8.*|arm_.*)$'; then NOPMU=0; else NOPMU=1; fi
G_DDR=""
if [ -d /sys/bus/event_source/devices/rockchip_ddr ]; then
  G_DDR="rockchip_ddr/read-bytes,rockchip_ddr/write-bytes,rockchip_ddr/cycles"
  G_CACHE="$G_CACHE,$G_DDR"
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
HAVE_VCG=0
command -v vcgencmd >/dev/null 2>&1 && vcgencmd get_throttled >/dev/null 2>&1 && HAVE_VCG=1
throttle_word() { if [ "$HAVE_VCG" = 1 ]; then vcgencmd get_throttled | sed -n 's/.*=\(0x[0-9a-fA-F]*\).*/\1/p'; else echo na; fi; }
PROC_N=0
snap() {         # snap FILE: the allocator's state just before a process (DESIGN §2f)
  {
    echo "uptime $(cut -d' ' -f1 /proc/uptime)"
    echo "== buddyinfo"; cat /proc/buddyinfo
    echo "== pagetypeinfo"; cat /proc/pagetypeinfo
    echo "== meminfo"; cat /proc/meminfo
    echo "== swaps"; cat /proc/swaps
    echo "== vmstat"; grep -E '^(nr_free_pages|nr_mlock|nr_unevictable|compact_|pgmigrate_|pswp)' /proc/vmstat
  } > "$1" 2>/dev/null
}
run() {          # run TOOL ARGS...: one measurement, wrapped with times (and, on a Pi 5,
  tool=$1; shift  # the firmware's throttle word before and after, which cpufreq cannot see)
  PROC_N=$((PROC_N + 1))
  n=$#; i=0       # --framemap-auto becomes --framemap $OUT/fmap/<process number>
  while [ "$i" -lt "$n" ]; do
    a=$1; shift
    if [ "$a" = --framemap-auto ]; then mkdir -p "$OUT/fmap"; set -- "$@" --framemap "$OUT/fmap/$PROC_N"
    else set -- "$@" "$a"; fi
    i=$((i + 1))
  done
  pre=null; up=null
  if [ -n "$STATE" ]; then
    mkdir -p "$OUT/pre"; snap "$OUT/pre/$PROC_N.txt"; pre=$PROC_N
    up=$(cut -d' ' -f1 /proc/uptime)
  fi
  th0=$(throttle_word)
  t0=$(date +%s.%N)
  res=$("$tool" "$@" 2>>"$OUT/stderr.txt" < /dev/null)
  rc=$?
  t1=$(date +%s.%N)
  th1=$(throttle_word)
  [ -n "$res" ] || res=null
  echo "$res" | grep -v '^{' >> "$OUT/stderr.txt"
  echo "$res" | grep '^{' | while read -r line; do
    printf '{"cluster":"%s","boot":"%s","section":"%s","state":"%s","proc_n":%s,"pre":%s,"uptime":%s,"freq_khz":%s,"rc":%s,"t0":%s,"t1":%s,"fw_throttle":["%s","%s"],"result":%s}\n' \
      "$LABEL" "$BOOT" "$SECTION" "$STATE" "$PROC_N" "$pre" "$up" "${CUR_KHZ:-0}" "$rc" "$t0" "$t1" "$th0" "$th1" "$line" >> "$OUT/runs.jsonl"
  done
  [ $rc = 0 ] || echo "  rc=$rc: $tool $*" >&2
}
idle() {         # idle SECONDS: an idle window for power, and DRAM bytes if a DRAM PMU exists
  if [ -n "$G_DDR" ]; then
    SAVE_SECTION=$SECTION; SECTION=idle
    run "$CEIL" --tests idle --seconds "$1" --events "$G_DDR"
    SECTION=$SAVE_SECTION
  else
    t0=$(date +%s.%N); sleep "$1"; t1=$(date +%s.%N)
    printf '{"cluster":"%s","boot":"%s","section":"idle","freq_khz":%s,"rc":0,"t0":%s,"t1":%s,"result":null}\n' \
      "$LABEL" "$BOOT" "${CUR_KHZ:-0}" "$t0" "$t1" >> "$OUT/runs.jsonl"
  fi
}
SEED=$(od -An -N4 -tu4 /dev/urandom 2>/dev/null | tr -d ' ' || echo 1)
shuffled() {     # shuffled FILE: print FILE's lines in a fresh random order
  SEED=$((SEED + 1))
  awk -v s="$SEED" 'BEGIN { srand(s) } { print rand() "\t" $0 }' "$1" | sort -k1,1n | cut -f2-
}
FMAPN=0
replicate() {    # replicate N FILE: N passes over FILE's command lines, each in a new random order.
  rep_n=$1; rep_f=$2; rep_i=0   # In the first FMAPN passes, lines with --frames (and framebench
  while [ "$rep_i" -lt "$rep_n" ]; do   # lines) also save their raw frame maps (DESIGN §2f).
    shuffled "$rep_f" > "$OUT/.order"
    while IFS= read -r line; do
      [ -n "$line" ] || continue
      fm=""
      if [ "$rep_i" -lt "$FMAPN" ]; then
        case " $line " in *" --frames "*|" FB "*) fm=--framemap-auto ;; esac
      fi
      set -- $line $fm
      case $1 in
        CEIL) shift; run "$CEIL" "$@" --shuffle "$SEED" ;;
        BENCH) shift; run "$BENCH" "$@" ;;
        E2E) shift; run "$E2E" "$@" ;;
        FB) shift; run "$FB" "$@" --seed "$SEED" ;;
        CALIB) shift; run "$CALIB" "$@" ;;
      esac
    done < "$OUT/.order"
    rep_i=$((rep_i + 1))
  done
  rm -f "$OUT/.order"
}

LAYOUTS="pow2 pow2pf pad pf blk blkpf"
ORDERS="real shuf25 shuf50 shuf75 shuffled sorted"
LADDER="qs_wirth qs_branchy qs_branchless net_scalar net_f32"

# Command lists: one line per measurement, "CEIL args" or "BENCH args"
# (no spaces inside arguments), run by `replicate` in shuffled order.
kernel_list() {  # kernel_list THREADS: the tier-1 kernel set
  for l in $LAYOUTS; do
    echo "BENCH --data $DATA --kernel k2 --variant net_i16 --layout $l $COMMON --threads $1"
    echo "BENCH --data $DATA --kernel fused --variant fused_i16 --layout $l $COMMON --threads $1"
  done
  echo "BENCH --data $DATA --kernel unfused --variant net_i16 --layout blk $COMMON --threads $1"
  echo "BENCH --data $DATA --kernel k2 --variant net_f32_i16 --layout blk $COMMON --threads $1"
  # the physical-layout rung (DESIGN §2c): pow2 with the stack's pages first-touched in random order
  echo "BENCH --data $DATA --kernel k2 --variant net_i16 --layout pow2 --touch shuffle $COMMON --threads $1"
  echo "BENCH --data $DATA --kernel fused --variant fused_i16 --layout pow2 --touch shuffle $COMMON --threads $1"
}
incore_list() {  # incore_list THREADS: in-core ceilings (pools of distinct blocks, half of L2)
  for v in net_i16 net_f32_i16; do
    echo "BENCH --data $DATA --kernel k2 --variant $v --incore $POOL $COMMON --threads $1"
  done
  echo "BENCH --data $DATA --kernel fused --variant fused_i16 --incore $POOL $COMMON --threads $1"
}
kstream_list() {  # kstream_list THREADS [EVENTS]: tier-1 k-stream points
  ev=""; [ -z "${2:-}" ] || ev="--events $2"
  k="--threads $1 --cpus $CPUS --reps $KREPS --min-seconds $KMIN --kmb $KMB $ev"
  echo "CEIL --tests kstream --k 1,2,4,8,12,16,24,32,47,64,96,141 --g 16 --pads 0,37 --pfd 0 $k"
  echo "CEIL --tests kstream --k 1,47,141 --g 16 --pads 0,37 --pfd $PFB $k"
  echo "CEIL --tests kstream --k 47,141 --g 64,128 --pads 0,37 --pfd 0,$PFB $k"
}
# The pad factorial's pads in lines. 1 and 65 spread cache sets but keep TLB sets aligned
# for k <= 64 (65 = 64 + 1 also moves pages); 8 and 32 leave 8 and 2 groups of planes;
# 37 spreads both. The one-page pad keeps every plane at the same page offset and moves
# whole pages: 64 lines at 4 KB pages, 256 at 16 KB pages (DESIGN §2d Rule 1, v6.2).
PADSET="0,1,8,32,37,64,65"
[ "$PAGE" != 16384 ] || PADSET="$PADSET,256"
phys_list() {    # phys_list [EVENTS]: the physical-layout factor (DESIGN §2c). The same virtual
  # layout with pages first-touched in order and in random order (frames scatter).
  ev=""; [ -z "${1:-}" ] || ev="--events $1"
  # both touch orders in one list, so replicate interleaves their processes
  for t in seq shuffle; do
    echo "CEIL --tests kstream --k 1,16,24,32,47,64,141 --g 16 --pads $PADSET --pfd 0 --touch $t --threads 1 --cpus $CPUS --reps $KREPS --min-seconds $KMIN --kmb $KMB $ev"
  done
}
pads_list() {    # pads_list [EVENTS]: the pad factorial at 1 thread, g = 16 B (pads: PADSET above)
  ev=""; [ -z "${1:-}" ] || ev="--events $1"
  echo "CEIL --tests kstream --k 1,8,16,24,32,47,64,96,141 --g 16 --pads $PADSET --pfd 0 --threads 1 --cpus $CPUS --reps $KREPS --min-seconds $KMIN --kmb $KMB $ev"
}
# DESIGN §2f (v6.4). Cache geometry is given explicitly (Cortex-A76 and -A55 TRMs, RK3588 DSU:
# 3 MB, 12-way L3); platform.txt records what sysfs says.
GEOM=""; L1GEOM=""
G_CAL="cpu_cycles,l1d_cache,l1d_cache_refill,l2d_cache_refill,l3d_cache_refill,dtlb_walk"
fmap_list() {    # fmap_list [EVENTS]: experiments 1 (one core) and 3 (all cores of the cluster).
  # Fresh state: every plane count; other states: the state test (1 core at 16, 32, 47; all cores at 47).
  ev=""; st="--stripe-times"; [ -z "${1:-}" ] || { ev="--events $1"; st=""; }
  if [ -z "$STATE" ] || [ "$STATE" = fresh ]; then k1="1,16,24,32,47,64,141"; k4="1,16,32,47"; else k1="16,32,47"; k4="47"; fi
  for t in seq shuffle; do
    echo "CEIL --tests kstream --k $k1 --g 16 --pads 0,37 --pfd 0 --touch $t --threads 1 --cpus $CPUS --reps $KREPS --min-seconds $KMIN --kmb $KMB --frames --mlock $st $GEOM $ev"
    echo "CEIL --tests kstream --k $k4 --g 16 --pads 0,37 --pfd 0 --touch $t --threads $NT --cpus $CPUS --reps $KREPS --min-seconds $KMIN --kmb $KMB --frames --mlock $GEOM $ev"
  done
  if [ -z "$ev" ]; then          # the instrument check's 16-byte read, in the same list
    echo "CEIL --tests read16 --threads 1 --cpus $CPUS --reps 5 --min-seconds $KMIN"
    echo "CEIL --tests read16 --threads $NT --cpus $CPUS --reps 5 --min-seconds $KMIN"
  fi
}
kstack_list() {  # kstack_list THREADS [EVENTS]: experiment 4, the median kernel in six layouts
  ev=""; [ -z "${2:-}" ] || ev="--events $2"
  for lt in pow2:seq pow2:shuffle pow2:shuffle-stack pow2:shuffle-other pad:seq pad:shuffle; do
    echo "BENCH --data $DATA --kernel k2 --variant net_i16 --layout ${lt%%:*} --touch ${lt#*:} $COMMON --threads $1 --frames --mlock $GEOM $ev"
  done
}
place_list() {   # place_list [EVENTS]: experiment 5, hand-placed frames on one core, one stripe per k
  ev=""; [ -z "${1:-}" ] || ev="--events $1"
  c="--pads 0,37 --stripes 1 --reps $KREPS --min-seconds $KMIN --cpu ${CPUS%%,*} $GEOM $ev"
  for m in ordered shuffled rand4k samel2 samel3; do echo "FB --mode $m --k 16,32,47 $c"; done
  for m in graded6 graded8 graded12 graded24; do echo "FB --mode $m --k 47 $c"; done
}
calib_list() {   # experiment 6: refill counters against known miss counts, and the one-plane read
  c="--cpu ${CPUS%%,*} --events $G_CAL $L1GEOM"
  echo "CALIB --mode randline $c"
  echo "CALIB --mode l1set $c"
  echo "CALIB --mode l1set --lines 5 $c"
  echo "CALIB --mode l1set --match va $c"
  echo "CALIB --mode l1set --match pa $c"
  echo "CEIL --tests kstream --threads 1 --cpus $CPUS --k 1 --g 64 --pads 37 --reps 3 --min-seconds $KMIN --kmb $KMB --events $G_CACHE"
}
stream_list() {  # stream_list THREADS: STREAM read and 16-byte read (the k = 1 reference)
  echo "CEIL --tests read,read16 --threads $1 --cpus $CPUS --reps 5 --min-seconds $KMIN"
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
  [ "$BOARD" != pi5 ] || [ "$PAGE" = 16384 ] || LABEL="$LABEL-p$((PAGE / 1024))k"
  [ -z "$CLUSTER_ONLY" ] || [ "$CLUSTER_ONLY" = "$LABEL" ] || continue
  [ "$THP" = never ] || LABEL="$LABEL-thp$THP"
  BENCH=$(bin_for "$CORE" bench); CEIL=$(bin_for "$CORE" ceilings); E2E=$(bin_for "$CORE" e2e)
  [ -x "$BENCH" ] || { echo "no $BENCH (run make cross on the dev machine)" >&2; continue; }
  NT=$(echo "$CPUS" | tr ',' '\n' | wc -l | tr -d ' ')
  OUT="$OUTBASE/$LABEL-boot$BOOT-$STAMP${STATE:+-$STATE}"
  mkdir -p "$OUT"
  echo "== $LABEL: cpus $CPUS, binaries $(dirname "$BENCH"), results $OUT" >&2
  "$BENCH" --kernel sysinfo > "$OUT/system.json"
  [ -f "$(dirname "$BENCH")/vectorize.txt" ] && cp "$(dirname "$BENCH")/vectorize.txt" "$OUT/"
  {
    echo "model: $MODEL"; uname -a; echo "page_size: $(getconf PAGESIZE)"
    cat /sys/kernel/mm/transparent_hugepage/enabled 2>/dev/null
    ls /sys/bus/event_source/devices 2>/dev/null | tr '\n' ' '; echo
    findmnt -T "$DATA" 2>/dev/null; lsblk -o NAME,MODEL,TRAN,ROTA,SIZE 2>/dev/null
    grep -E '^(MemTotal|SwapTotal)' /proc/meminfo; cat /proc/swaps 2>/dev/null
    for d in /sys/devices/system/cpu/cpu${CPUS%%,*}/cache/index*; do
      [ -d "$d" ] && echo "cache $(basename "$d"): L$(cat "$d/level") $(cat "$d/type") $(cat "$d/size")" \
        "ways $(cat "$d/ways_of_associativity" 2>/dev/null) sets $(cat "$d/number_of_sets" 2>/dev/null)" \
        "line $(cat "$d/coherency_line_size" 2>/dev/null)"
    done
    [ -z "$STATE" ] || echo "state: $STATE; uptime $(cut -d' ' -f1 /proc/uptime) s"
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

  L=$OUT/.list
  case $CORE in
    a76) GEOM="--l2 1024,8 --l3 4096,12"; L1GEOM="--l1 256,4 --l2 1024,8" ;;
    a55) GEOM="--l2 512,4 --l3 4096,12"; L1GEOM="--l1 128,4 --l2 512,4" ;;
    *) GEOM=""; L1GEOM="" ;;    # dev host: the tools read sysfs
  esac
  CALIB=$(bin_for "$CORE" calib)
  if [ -n "$STATE" ] && [ "$IS_ROOT" = 1 ]; then  # DESIGN §2f: mlocked buffers must not migrate
    if [ -e /proc/sys/vm/compact_unevictable_allowed ]; then   # absent without compaction (RK3588 vendor kernel)
      save_file /proc/sys/vm/compact_unevictable_allowed
      echo 0 > /proc/sys/vm/compact_unevictable_allowed && note "vm.compact_unevictable_allowed: 0"
    fi
    save_file /proc/sys/vm/max_map_count; echo 4000000 > /proc/sys/vm/max_map_count
  fi

  if want check; then SECTION=check       # day-1 rule: --check must pass on the board first
    out=$(QUICK=1 THREADS="$NT" sh "$ROOT/tests/check_all.sh" "$BENCH" "$DATA" 2>&1)
    passed=$(echo "$out" | tail -1 | sed -n 's/^\([0-9]*\)\/\([0-9]*\) passed$/\1 \2/p')
    ok=false; echo "$out" | grep -q '^FAIL' || ok=true
    printf '{"cluster":"%s","boot":"%s","section":"check","state":"%s","freq_khz":%s,"rc":0,"t0":0,"t1":0,"result":{"test":"check_all","passed":%s,"total":%s,"ok":%s}}\n' \
      "$LABEL" "$BOOT" "$STATE" "${CUR_KHZ:-0}" "${passed%% *}" "${passed##* }" "$ok" >> "$OUT/runs.jsonl"
    echo "$out" > "$OUT/check.txt"
    if [ "$ok" != true ]; then
      note "correctness check FAILED; see check.txt; skipping $LABEL"
      [ -n "$PWRPID" ] && kill "$PWRPID" 2>/dev/null
      printf '%s' "$NOTES" > "$OUT/notes.txt"
      continue
    fi
    note "correctness check passed: ${passed%% *}/${passed##* }"
  fi

  if want tune; then SECTION=tune
    best=4; bestt=999
    for p in 1 2 4 8 16; do
      run "$BENCH" --data "$DATA" --kernel k2 --variant net_i16 --layout pf --pf "$p" --cpus "$CPUS" \
          --threads "$NT" --runs 3 --warmup 1 --min-seconds "$MINS"
      t=$(tail -1 "$OUT/runs.jsonl" | sed -n 's/.*"t_med":\([0-9.e-]*\).*/\1/p')
      if [ -n "$t" ] && awk -v a="$t" -v b="$bestt" 'BEGIN{exit !(a < b)}'; then best=$p; bestt=$t; fi
    done
    echo "$best" > "$OUTBASE/pf-$LABEL.txt"
    note "prefetch distance tuned: $best groups (stored in $OUTBASE/pf-$LABEL.txt)"
    PFG=$best; PFB=$((PFG * 128)); COMMON="--cpus $CPUS --runs $RUNS --warmup $WARM --min-seconds $MINS --pf $PFG"
  fi

  if want ceilings; then SECTION=ceilings
    if [ "$QUICK" = 1 ]; then idle 2; else idle 30; fi
    : > "$L"; for th in 1 "$NT"; do stream_list "$th" >> "$L"; done
    replicate "$KPROC" "$L"
    for th in 1 "$NT"; do
      run "$CEIL" --threads "$th" --cpus "$CPUS" --reps "$KREPS" --min-seconds "$KMIN" \
          --tests copy,triad,fma,add_f32,minmax_f32,minmax_i16,minmax_scalar,div_f32,branch
    done
    run "$CEIL" --threads 1 --cpus "$CPUS" --tests branch --events "$G_BRANCH" --reps 3
    for th in 1 "$NT"; do                       # refill calibration on STREAM-like reads
      run "$CEIL" --tests kstream --threads "$th" --cpus "$CPUS" --k 1 --g 64 --pads 37 \
          --reps 3 --min-seconds "$KMIN" --kmb "$KMB" --events "$G_CACHE"
    done
  fi

  if want kstream; then SECTION=kstream     # includes the pow2/pad knee sweep
    if [ "$THP" = never ]; then
      : > "$L"; for th in 1 "$NT"; do kstream_list "$th" >> "$L"; done
    else                                     # THP always (tier 2): the 1-thread page-size test only
      echo "CEIL --tests kstream --k 1,2,4,8,12,16,24,32,47,64,96,141 --g 16 --pads 0,37 --pfd 0 --threads 1 --cpus $CPUS --reps $KREPS --min-seconds $KMIN --kmb $KMB" > "$L"
    fi
    replicate "$KPROC" "$L"
  fi

  if want knee; then SECTION=knee           # counter passes over the same points
    : > "$L"; for th in 1 "$NT"; do kstream_list "$th" "$G_CACHE" >> "$L"; kstream_list "$th" "$G_TLB" >> "$L"; done
    replicate 3 "$L"
  fi

  if want pads; then SECTION=pads           # cache-set vs TLB-set vs prefetcher (DESIGN 2, RQ1)
    pads_list > "$L"
    replicate "$KPROC" "$L"
    if [ "$NOPMU" = 0 ]; then { pads_list "$G_CACHE"; pads_list "$G_TLB"; } > "$L"; replicate 3 "$L"; fi
  fi

  if want pad2048 && [ "$THP" != never ]; then SECTION=pad2048   # DESIGN §2d Rule 2 (2 MB pages):
    # a 128 KiB pad keeps every set index below bit 17 aliased and moves the bits above it
    echo "CEIL --tests kstream --k 16,24,32,47,64,141 --g 16 --pads 0,37,2048 --pfd 0 --threads 1 --cpus $CPUS --reps $KREPS --min-seconds $KMIN --kmb $KMB" > "$L"
    replicate "$KPROC" "$L"
  fi

  FB=$(bin_for "$CORE" framebench)
  if want framebench && [ -x "$FB" ] && [ "$PAGE" = 4096 ] && [ "$IS_ROOT" = 1 ]; then SECTION=framebench
    # DESIGN §2e: the same virtual layout on constructed physical layouts (needs 2 MB THP
    # under madvise, pagemap PFNs and many mappings)
    save_file /proc/sys/vm/max_map_count; echo 4000000 > /proc/sys/vm/max_map_count
    save_file /sys/kernel/mm/transparent_hugepage/enabled; echo madvise > /sys/kernel/mm/transparent_hugepage/enabled
    : > "$L"
    for m in ordered shuffled rand run4 run16 run64 crowd align block; do
      echo "FB --mode $m --k 47,141 --pads 0,37 --reps $KREPS --min-seconds $KMIN --cpu ${CPUS%%,*}" >> "$L"
    done
    replicate 6 "$L"
    echo "$THP" > /sys/kernel/mm/transparent_hugepage/enabled
  fi

  if want phys; then SECTION=phys           # physical layout: shuffled first touch (DESIGN §2c)
    phys_list > "$L"
    replicate "$KPROC" "$L"
    if [ "$NOPMU" = 0 ]; then { phys_list "$G_CACHE"; phys_list "$G_TLB"; } > "$L"; replicate 3 "$L"; fi
  fi

  # ---- DESIGN §2f (v6.4); tools/run_v64.sh names these sections and the state
  if want fmap; then SECTION=fmap          # experiments 1 and 3 (timing, frame maps, stripe times)
    fmap_list > "$L"
    FMAPN=2; replicate "$KPROC" "$L"; FMAPN=0
  fi

  if want fmapcnt && [ "$NOPMU" = 0 ]; then SECTION=fmapcnt   # their counters, each with its own frame map
    fmap_list "$G_CACHE" > "$L"
    if [ -z "$STATE" ] || [ "$STATE" = fresh ]; then fmap_list "$G_TLB" | grep -e "--threads 1 " >> "$L"; fi
    replicate 3 "$L"
  fi

  if want kstack; then SECTION=kstack      # experiment 4 (timing)
    : > "$L"; for th in 1 "$NT"; do kstack_list "$th" >> "$L"; done
    FMAPN=1; replicate "$NPROC" "$L"; FMAPN=0
  fi

  if want kstackcnt && [ "$NOPMU" = 0 ]; then SECTION=kstackcnt
    : > "$L"; for th in 1 "$NT"; do kstack_list "$th" "$G_CACHE" >> "$L"; done
    replicate 3 "$L"
  fi

  FB=$(bin_for "$CORE" framebench)
  if want place && [ -x "$FB" ] && [ "$PAGE" = 4096 ] && [ "$IS_ROOT" = 1 ]; then SECTION=place   # experiment 5
    save_file /proc/sys/vm/max_map_count; echo 4000000 > /proc/sys/vm/max_map_count
    place_list > "$L"
    FMAPN=1; replicate 6 "$L"; FMAPN=0
    if [ "$NOPMU" = 0 ]; then place_list "$G_CACHE" > "$L"; replicate 3 "$L"; fi
  fi

  if want calib && [ -x "$CALIB" ] && [ "$NOPMU" = 0 ]; then SECTION=calib   # experiment 6
    calib_list > "$L"
    replicate 3 "$L"
  fi

  if want kernels; then SECTION=kernels
    : > "$L"; for th in 1 "$NT"; do kernel_list "$th" >> "$L"; done
    replicate "$NPROC" "$L"
  fi

  if want incore; then SECTION=incore
    : > "$L"; for th in 1 "$NT"; do incore_list "$th" >> "$L"; done
    replicate "$NPROC" "$L"
    for v in $LADDER; do
      run "$BENCH" --data "$DATA" --kernel k2 --variant "$v" --incore "$POOL" $COMMON --threads 1 --events "$G_BRANCH"
    done
  fi

  if want ladder; then SECTION=ladder
    case $CORE in a76|x86) ladder_ok=1 ;; *) ladder_ok=0 ;; esac
    if [ $ladder_ok = 1 ] || [ "$TIER" -ge 2 ]; then
      : > "$L"
      for v in $LADDER; do
        for o in $ORDERS; do
          echo "BENCH --data $DATA --kernel k2 --variant $v --layout blk --order $o $COMMON --threads 1" >> "$L"
        done
      done
      replicate "$NPROC" "$L"
      for v in $LADDER; do
        for o in $ORDERS; do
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

  if want dvfs; then SECTION=dvfs           # RQ5: the same points at f_lo
    cluster_clock "$CPUS" lo
    note "DVFS low point: $CUR_KHZ kHz"
    : > "$L"
    for th in 1 "$NT"; do
      stream_list "$th" >> "$L"; kstream_list "$th" >> "$L"
      kernel_list "$th" >> "$L"; incore_list "$th" >> "$L"
    done
    replicate "$NPROC" "$L"
    for th in 1 "$NT"; do
      run "$CEIL" --threads "$th" --cpus "$CPUS" --reps "$KREPS" --min-seconds "$KMIN" --tests minmax_i16,minmax_f32,div_f32
    done
    for d in /sys/class/devfreq/*; do [ -r "$d/cur_freq" ] && note "devfreq $(basename "$d") at f_lo: $(cat "$d/cur_freq")"; done
    cluster_clock "$CPUS" hi
  fi

  if want e2e && [ -x "$E2E" ] && [ -d "$DATA/cog" ]; then SECTION=e2e
    if [ "$BOARD" = pi5 ] || [ "$TIER" -ge 2 ] || [ -n "$ONLY" ]; then
      : > "$L"
      for m in separate fused; do
        for d in libdeflate zlib; do
          echo "E2E --data $DATA --decoder $d --mode $m --threads $NT --cpus $CPUS --runs $RUNS" >> "$L"
        done
      done
      replicate "$NPROC" "$L"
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
  rm -f "$L"                                 # the scratch command list
  printf '%s' "$NOTES" > "$OUT/notes.txt"
  echo "== $LABEL done: $( { wc -l < "$OUT/runs.jsonl"; } 2>/dev/null || echo 0) runs" >&2
  IFS='
'
done
IFS=$OLDIFS
