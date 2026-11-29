#!/bin/sh
# tools/check_asm.sh OBJECT OBJDUMP   e.g. build/a76/k2_scalar.o aarch64-linux-gnu-objdump
set -e
"$2" -d --no-show-raw-insn "$1" > "$1.dis"
python3 "$(dirname "$0")/check_asm.py" "$1.dis"
