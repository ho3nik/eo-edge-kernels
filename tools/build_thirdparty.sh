#!/bin/sh
# Build the vendored decoders as static libraries for one target.
#   tools/build_thirdparty.sh CC "CFLAGS" OUTDIR AR
# libdeflate (MIT) and zlib (zlib license): decompression sources only.
set -e
CC=$1; CFLAGS=$2; OUT=$3; AR=${4:-ar}
TP=$(dirname "$0")/../third_party
mkdir -p "$OUT/tp"
rm -f "$OUT"/tp/*.o
for f in deflate_decompress zlib_decompress adler32 utils arm/cpu_features x86/cpu_features; do
  n=$(echo "$f" | tr '/' '_')
  $CC $CFLAGS -w -I"$TP/libdeflate" -c "$TP/libdeflate/lib/$f.c" -o "$OUT/tp/ld_$n.o"
done
$AR rcs "$OUT/libdeflate.a" "$OUT"/tp/ld_*.o
for f in inflate inftrees inffast adler32 crc32 zutil uncompr; do
  $CC $CFLAGS -w -I"$TP/zlib" -c "$TP/zlib/$f.c" -o "$OUT/tp/z_$f.o"
done
$AR rcs "$OUT/libz.a" "$OUT"/tp/z_*.o
