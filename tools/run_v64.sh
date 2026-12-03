#!/bin/sh
# One boot of the DESIGN §2f (v6.4) campaign. Start it as root right after the
# board boots: the fresh state needs its first measurement within 5 minutes.
#
#   sudo sh tools/run_v64.sh             one boot, about 1.5 to 2 hours on the Orange Pi 5 Pro
#   sudo sh tools/run_v64.sh --quick     a few-minute smoke test of every step; its results go
#                                        to results/v64-quick and are never analyzed with the rest
#
# Options: --out DIR (default results/v64)  --data DIR  --fill-dir DIR (default /var/tmp/eok-fill)
#
# The steps, in order (DESIGN §2f):
#   fresh    experiments 1 and 3 in one list, then 4 and 5, then the counter processes
#   calib    experiment 6, the counter calibration
#   late     the state test: experiment 1 at 16, 32 and 47 planes, 3 at 47, 4
#   frag     files about the size of the RAM are read to fill the page cache, then
#            fraghelper allocates 80% of MemAvailable, writes it in a random order, frees
#            a random half page by page and holds the rest while the state test runs
#   compact  the helper exits, caches are dropped and memory compacted; the state test
#   end      the correctness check on both core types
# Each step is one tools/run.sh call, so each has its own directory,
# results/v64/<cluster>-boot<id>-<time>-<state>/. The driver's log is
# results/v64/driver-boot<id>.log. The page-cache files stay in --fill-dir for
# the next boots (delete them after the last one).
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OUT=$ROOT/results/v64
FILL=/var/tmp/eok-fill
QUICK=""
DATA=""
while [ $# -gt 0 ]; do
  case $1 in
    --quick) QUICK=--quick; OUT=$ROOT/results/v64-quick ;;
    --out) OUT=$2; shift ;;
    --data) DATA="--data $2"; shift ;;
    --fill-dir) FILL=$2; shift ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
  shift
done
[ "$(id -u)" = 0 ] || { echo "run as root: sudo sh tools/run_v64.sh" >&2; exit 2; }

MODEL=$( { tr -d '\0' < /proc/device-tree/model; } 2>/dev/null || hostname)
case $MODEL in
  *"Orange Pi 5"*|*RK3588*|*rk3588*) BIG="--cluster rk-a76"; LITTLE="--cluster rk-a55"; HELPERBIN=$ROOT/build/a55/fraghelper ;;
  *) BIG=""; LITTLE=skip; HELPERBIN=""
     for d in "$ROOT"/build/gcc "$ROOT"/build/cc "$ROOT"/build/clang; do
       [ -x "$d/fraghelper" ] && { HELPERBIN=$d/fraghelper; break; }
     done ;;
esac
BOOT=$(cut -c1-8 /proc/sys/kernel/random/boot_id 2>/dev/null || echo noboot)
mkdir -p "$OUT"
LOG=$OUT/driver-boot$BOOT.log

main() {
  log() { echo "== $(date -u +%H:%M:%S) uptime $(cut -d' ' -f1 /proc/uptime) s: $*"; }
  up=$(cut -d. -f1 /proc/uptime)
  log "start, $MODEL, boot $BOOT"
  [ "$up" -le 240 ] || log "NOTE: the board has been up ${up} s; the fresh state needs its first measurement within 300 s of boot"
  [ -n "$QUICK" ] || ! ls "$OUT"/*-boot"$BOOT"-* >/dev/null 2>&1 || log "NOTE: this boot already has runs in $OUT; reboot first for a new fresh state"

  # for the whole boot: locked pages stay put, placed pages may be many mappings
  CUA=$(cat /proc/sys/vm/compact_unevictable_allowed 2>/dev/null || echo "")
  MMC=$(cat /proc/sys/vm/max_map_count)
  HELPER=""
  restore() {
    [ -z "$HELPER" ] || kill "$HELPER" 2>/dev/null
    [ -z "$CUA" ] || echo "$CUA" > /proc/sys/vm/compact_unevictable_allowed 2>/dev/null
    echo "$MMC" > /proc/sys/vm/max_map_count 2>/dev/null
  }
  trap restore EXIT
  trap 'restore; trap - EXIT; exit 130' INT TERM
  [ -z "$CUA" ] || echo 0 > /proc/sys/vm/compact_unevictable_allowed
  echo 4000000 > /proc/sys/vm/max_map_count

  step() {   # step STATE CLUSTER SECTIONS
    [ "$2" != skip ] || return 0
    log "$1: $3 ${2#--cluster }"
    sh "$ROOT/tools/run.sh" --out "$OUT" --state "$1" $2 --only "$3" $QUICK $DATA
  }
  state_test() {   # the late, fragmented and compacted states
    step "$1" "$BIG" fmap,fmapcnt,kstack
    step "$1" "$LITTLE" kstack
  }

  # 1. fresh
  step fresh "$BIG" fmap
  step fresh "$BIG" kstack,place
  step fresh "$LITTLE" kstack
  step fresh "$BIG" fmapcnt,kstackcnt
  step fresh "$LITTLE" kstackcnt
  # experiment 6
  step calib "$BIG" calib
  step calib "$LITTLE" calib
  # 2. late
  state_test late
  # 3. fragmented: fill the page cache with files of about the RAM size, then the helper
  ram_mb=$(awk '/^MemTotal/ { print int($2 / 1024) }' /proc/meminfo)
  want_mb=$ram_mb; [ -z "$QUICK" ] || want_mb=512
  mkdir -p "$FILL"
  free_mb=$(df -Pm "$FILL" | awk 'NR == 2 { print $4 }')
  have_mb=$(du -sm "$FILL" | cut -f1)
  room=$((free_mb + have_mb - 2048))
  [ "$want_mb" -le "$room" ] || want_mb=$room
  n=$((want_mb / 256))
  if [ "$n" -lt 2 ]; then
    log "NOTE: page-cache fill skipped: only $free_mb MB free in $FILL"
  else
    log "page cache: $n files of 256 MB in $FILL (RAM $ram_mb MB)"
    i=1
    while [ "$i" -le "$n" ]; do
      [ "$(stat -c %s "$FILL/f$i" 2>/dev/null || echo 0)" = 268435456 ] ||
        dd if=/dev/zero of="$FILL/f$i" bs=1M count=256 2>/dev/null
      i=$((i + 1))
    done
    sync
    i=1; while [ "$i" -le "$n" ]; do cat "$FILL/f$i" > /dev/null; i=$((i + 1)); done
    log "page cache filled: $(awk '/^(MemFree|Cached|MemAvailable)/ { printf "%s %d MB  ", $1, $2 / 1024 }' /proc/meminfo)"
  fi
  if [ -x "$HELPERBIN" ]; then
    share=0.8; [ -z "$QUICK" ] || share=0.3
    "$HELPERBIN" --share "$share" > "$OUT/.helper-$BOOT" 2>&1 &
    HELPER=$!
    i=0
    while [ "$i" -lt 900 ]; do
      grep -q '^ready' "$OUT/.helper-$BOOT" 2>/dev/null && break
      kill -0 "$HELPER" 2>/dev/null || break
      sleep 1; i=$((i + 1))
    done
    if grep -q '^ready' "$OUT/.helper-$BOOT"; then
      log "helper holds $(awk '/^ready/ { print $2 " MB, freed " $3 " MB page by page" }' "$OUT/.helper-$BOOT")"
      log "after the helper: $(awk '/^(MemFree|MemAvailable|SwapFree)/ { printf "%s %d MB  ", $1, $2 / 1024 }' /proc/meminfo)"
    else
      log "NOTE: the helper did not start: $(cat "$OUT/.helper-$BOOT")"
    fi
  else
    log "NOTE: no fraghelper binary ($HELPERBIN); the fragmented state has only the page-cache fill"
  fi
  state_test frag
  # 4. compacted
  if [ -n "$HELPER" ]; then kill -TERM "$HELPER" 2>/dev/null; wait "$HELPER" 2>/dev/null; HELPER=""; fi
  rm -f "$OUT/.helper-$BOOT"
  sync; echo 3 > /proc/sys/vm/drop_caches
  if [ -w /proc/sys/vm/compact_memory ]; then
    echo 1 > /proc/sys/vm/compact_memory
    log "caches dropped, memory compacted"
  else
    log "NOTE: this kernel has no /proc/sys/vm/compact_memory; the compacted state runs right after the helper exits"
  fi
  state_test compact
  # end: the correctness check on both core types
  step end "$BIG" check
  step end "$LITTLE" check
  log "done; analyze with: python3 python/analyze_v64.py $OUT"
}

main 2>&1 | tee -a "$LOG"
