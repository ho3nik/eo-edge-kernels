# make            build bench, ceilings, libeok.so with $(CC)
# make CC=clang   another compiler (outputs go to build/<compiler>/)
# make T=47       median network size = number of scenes in the stack
CC ?= cc
T ?= 47
ARCH := $(shell uname -m)
ifneq (,$(filter $(ARCH),aarch64 arm64))
  TUNE ?= -mcpu=native
else
  TUNE ?= -march=native
endif
CFLAGS ?= -O3 $(TUNE) -Wall -Wextra
CCNAME := $(notdir $(firstword $(CC)))
CCVER := $(shell $(CC) --version 2>/dev/null | head -1 | tr -d '"()' | cut -c1-60)
OUT := build/$(CCNAME)
DEFS := -DEOK_CC='"$(CCVER)"'
SRC := src/k1_ndvi.c src/k2_median.c src/k3_gistar.c
HDR := src/kernels.h src/simd.h src/par.h src/network.h

all: $(OUT)/bench $(OUT)/ceilings $(OUT)/libeok.so

src/network.h: tools/gen_network.py
	python3 tools/gen_network.py --T $(T) --name NET > $@

$(OUT)/bench: src/bench.c $(SRC) $(HDR) | $(OUT)
	$(CC) $(CFLAGS) $(DEFS) -o $@ src/bench.c $(SRC) -lpthread -lm

$(OUT)/ceilings: src/ceilings.c src/simd.h src/par.h | $(OUT)
	$(CC) $(CFLAGS) $(DEFS) -o $@ src/ceilings.c -lpthread -lm

$(OUT)/libeok.so: $(SRC) $(HDR) | $(OUT)
	$(CC) $(CFLAGS) -fPIC -shared -o $@ $(SRC) -lpthread -lm

# which loops the compiler vectorized (kept with the results)
$(OUT)/vectorize.txt: $(SRC) $(HDR) | $(OUT)
	-$(CC) $(CFLAGS) -fopt-info-vec-optimized -c $(SRC) -o /dev/null 2> $@ || \
	 $(CC) $(CFLAGS) -Rpass=loop-vectorize -c src/k1_ndvi.c -o /dev/null 2> $@

$(OUT):
	mkdir -p $@

clean:
	rm -rf build

.PHONY: all clean
