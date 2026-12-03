# make               native build with $(CC): build/<compiler>/{bench,ceilings,e2e,framebench,calib,fraghelper}
# make CC=clang      another compiler
# make cross         static aarch64 binaries for the boards:
#                    build/a76 (Raspberry Pi 5, RK3588S big cores)
#                    build/a55 (RK3588S little cores), build/a57 (Jetson Nano)
# make check-asm     disassembly checks for the scalar RQ3 variants
# make T=47          median network size = number of scenes in the stack
#
# Every build uses -ffp-contract=off: an FMA would round NDVI*1e4 once instead
# of twice and break the exact int16 match with the NumPy reference.
CC ?= cc
T ?= 47
ARCH := $(shell uname -m)
ifneq (,$(filter $(ARCH),aarch64 arm64))
  TUNE ?= -mcpu=native
else
  TUNE ?= -march=native
endif
OPT ?= -O3
WARN := -Wall -Wextra
FP := -ffp-contract=off -D_GNU_SOURCE
NOVEC := -fno-tree-vectorize -fno-tree-slp-vectorize
CROSS ?= aarch64-linux-gnu-gcc

CCNAME := $(notdir $(firstword $(CC)))
CCVER := $(shell $(CC) --version 2>/dev/null | head -1 | tr -d '"()' | cut -c1-60)
OUT := build/$(CCNAME)

KSRC := src/k1_ndvi.c src/k2_median.c src/k3_gistar.c src/layout.c
HDR := src/kernels.h src/simd.h src/par.h src/network.h src/sysinfo.h
LIBDEFLATE := third_party/libdeflate
ZLIB := third_party/zlib
CROSS_AR ?= aarch64-linux-gnu-ar

all: $(OUT)/bench $(OUT)/ceilings $(OUT)/e2e $(OUT)/kstream_check $(OUT)/framebench $(OUT)/calib $(OUT)/fraghelper \
     $(OUT)/physmap_check $(OUT)/vectorize.txt

src/network.h: tools/gen_network.py
	python3 tools/gen_network.py --T $(T) --name NET > $@

# straight-line k-stream loops, one per (k, g, prefetch) (generated, not kept in git)
src/kstream_gen.h: tools/gen_kstream.py
	python3 tools/gen_kstream.py > $@

# --- one rule set per target directory -------------------------------------
# $(1) = output dir, $(2) = compiler, $(3) = tuning flags, $(4) = extra link
# flags, $(5) = archiver
define BUILD
$(1)/k2_scalar.o: src/k2_scalar.c src/network.h | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) $(NOVEC) -c src/k2_scalar.c -o $$@

$(1)/bench: src/bench.c src/sysinfo.c $(1)/k2_scalar.o $(KSRC) $(HDR) | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) -DEOK_CC='"$(shell $(2) --version 2>/dev/null | head -1 | tr -d '"()' | cut -c1-60)"' \
	    -o $$@ src/bench.c src/sysinfo.c $(KSRC) $(1)/k2_scalar.o $(4) -lpthread -lm

$(1)/kstream_check: tests/kstream_check.c src/simd.h src/par.h src/kstream_gen.h | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) -o $$@ tests/kstream_check.c $(4) -lpthread

$(1)/ceilings: src/ceilings.c src/sysinfo.c src/simd.h src/par.h src/sysinfo.h src/kstream_gen.h | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) -o $$@ src/ceilings.c src/sysinfo.c $(4) -lpthread -lm

$(1)/framebench: tools/framebench.c src/sysinfo.c src/simd.h src/physmap.h src/sysinfo.h src/par.h src/kstream_gen.h | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) -o $$@ tools/framebench.c src/sysinfo.c $(4) -lpthread -lm

# DESIGN §2f: counter calibration, the fragmenting helper, and the frame-metric checks
$(1)/calib: tools/calib.c src/sysinfo.c src/simd.h src/physmap.h src/sysinfo.h src/par.h | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) -o $$@ tools/calib.c src/sysinfo.c $(4) -lpthread -lm

$(1)/fraghelper: tools/fraghelper.c src/physmap.h | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) -o $$@ tools/fraghelper.c $(4)

$(1)/physmap_check: tests/physmap_check.c src/physmap.h | $(1)
	$(2) -O2 $(WARN) $(FP) -o $$@ tests/physmap_check.c $(4) -lm

# which loops the compiler vectorized; tools/run.sh copies it into each results directory
$(1)/vectorize.txt: $(KSRC) $(HDR) | $(1)
	for f in $(KSRC); do $(2) $(OPT) $(3) $(FP) -fopt-info-vec-optimized -c $$$$f -o /dev/null 2>&1 || \
	  $(2) $(OPT) $(3) $(FP) -Rpass=loop-vectorize -c $$$$f -o /dev/null 2>&1; done > $$@

$(1)/libdeflate.a $(1)/libz.a: tools/build_thirdparty.sh | $(1)
	sh tools/build_thirdparty.sh "$(2)" "$(OPT) $(3) $(FP)" $(1) $(5)

$(1)/e2e: src/e2e.c src/sysinfo.c $(1)/k2_scalar.o $(KSRC) $(HDR) $(1)/libdeflate.a $(1)/libz.a | $(1)
	$(2) $(OPT) $(3) $(WARN) $(FP) -I$(LIBDEFLATE) -I$(ZLIB) \
	    -DEOK_CC='"$(shell $(2) --version 2>/dev/null | head -1 | tr -d '"()' | cut -c1-60)"' \
	    -o $$@ src/e2e.c src/sysinfo.c $(KSRC) $(1)/k2_scalar.o $(1)/libdeflate.a $(1)/libz.a $(4) -lpthread -lm

$(1):
	mkdir -p $(1)
endef

$(eval $(call BUILD,$(OUT),$(CC),$(TUNE),,ar))
$(eval $(call BUILD,build/a76,$(CROSS),-mcpu=cortex-a76,-static,$(CROSS_AR)))
$(eval $(call BUILD,build/a55,$(CROSS),-mcpu=cortex-a55,-static,$(CROSS_AR)))
$(eval $(call BUILD,build/a57,$(CROSS),-mcpu=cortex-a57,-static,$(CROSS_AR)))

V64 := framebench calib fraghelper physmap_check
cross: build/a76/bench build/a76/ceilings build/a76/e2e build/a76/kstream_check build/a76/vectorize.txt \
       build/a55/bench build/a55/ceilings build/a55/e2e build/a55/kstream_check build/a55/vectorize.txt \
       build/a57/bench build/a57/ceilings build/a57/e2e build/a57/kstream_check build/a57/vectorize.txt \
       $(foreach c,a76 a55 a57,$(addprefix build/$(c)/,$(V64)))

# the binaries the RK3588 board needs (both of its core types)
cross-rk: $(foreach c,a76 a55,$(addprefix build/$(c)/,bench ceilings kstream_check vectorize.txt $(V64)))

check-asm: build/a76/bench $(OUT)/bench
	sh tools/check_asm.sh build/a76/k2_scalar.o aarch64-linux-gnu-objdump
	sh tools/check_asm.sh $(OUT)/k2_scalar.o objdump

clean:
	rm -rf build *.o

.PHONY: all cross cross-rk clean check-asm
