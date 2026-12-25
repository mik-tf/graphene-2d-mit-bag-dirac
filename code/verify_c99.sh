#!/usr/bin/env bash
# Build and verify cert_graphene_mitbag.c at -O2 and -O0 with strict zero-libm flags,
# check assembly and linkage, verify -O0 == -O2 byte identity, and print O2 output.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BUILD_DIR="${1:-$SCRIPT_DIR/build_bin}"
mkdir -p "$BUILD_DIR"

CFLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin -Wall -Wextra -Werror"
gcc -O2 $CFLAGS "$SCRIPT_DIR/cert_graphene_mitbag.c" -o "$BUILD_DIR/cert_O2"
gcc -O0 $CFLAGS "$SCRIPT_DIR/cert_graphene_mitbag.c" -o "$BUILD_DIR/cert_O0"

for b in cert_O2 cert_O0; do
    cnt=$(objdump -d "$BUILD_DIR/$b" | grep -cE 'vfmadd|vfmsub|vfnmadd|vfnmsub|sqrtsd|fsqrt|\bfld|\bfstp' || true)
    if [ "$cnt" -ne 0 ]; then
        echo "FAIL: $b contains $cnt forbidden instructions" >&2
        exit 1
    fi
    if ldd "$BUILD_DIR/$b" | grep -qi libm; then
        echo "FAIL: $b links libm" >&2
        exit 1
    fi
done

"$BUILD_DIR/cert_O2" > "$BUILD_DIR/cert_O2.txt"
"$BUILD_DIR/cert_O0" > "$BUILD_DIR/cert_O0.txt"
diff -u "$BUILD_DIR/cert_O0.txt" "$BUILD_DIR/cert_O2.txt" >&2
cat "$BUILD_DIR/cert_O2.txt"
