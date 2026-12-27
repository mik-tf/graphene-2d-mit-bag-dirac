#!/usr/bin/env bash
# End-to-end reproduction script for graphene-2d-mit-bag-dirac-paper.
# Builds cert_graphene_mitbag.c at -O2 and -O0 with strict zero-libm flags,
# audits assembly for 0 FMA / 0 hwsqrt / 0 x87 / 0 libm, verifies byte-identical
# -O0 == -O2 output, runs the 40-digit mpmath crosscheck, and verifies Lean 4.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
BUILD_DIR="${1:-$ROOT/build_bin}"
mkdir -p "$BUILD_DIR" "$ROOT/out"
cd "$ROOT"

CFLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin -Wall -Wextra -Werror"
gcc -O2 $CFLAGS cert_graphene_mitbag.c -o "$BUILD_DIR/cert_O2"
gcc -O0 $CFLAGS cert_graphene_mitbag.c -o "$BUILD_DIR/cert_O0"

{
    echo "CFLAGS=$CFLAGS"
    for b in cert_O2 cert_O0; do
        fma_cnt=$(objdump -d "$BUILD_DIR/$b" | grep -cE 'vfmadd|vfmsub|vfnmadd|vfnmsub' || true)
        bad_cnt=$(objdump -d "$BUILD_DIR/$b" | grep -cE 'vfmadd|vfmsub|vfnmadd|vfnmsub|sqrtsd|fsqrt|\bfld|\bfstp' || true)
        if [ "$bad_cnt" -ne 0 ]; then
            echo "FAIL: $b contains $bad_cnt forbidden instructions"
            exit 1
        fi
        if ldd "$BUILD_DIR/$b" | grep -qi libm; then
            echo "FAIL: $b links libm"
            exit 1
        fi
        echo "$b: FMA=$fma_cnt forbidden_ops=$bad_cnt libm=0"
    done
} > out/c99_audit.txt

"$BUILD_DIR/cert_O2" > out/cert_graphene_mitbag_O2.txt
"$BUILD_DIR/cert_O0" > out/cert_graphene_mitbag_O0.txt
diff -u out/cert_graphene_mitbag_O0.txt out/cert_graphene_mitbag_O2.txt

sha_o0=$(sha256sum out/cert_graphene_mitbag_O0.txt | awk '{print $1}')
sha_o2=$(sha256sum out/cert_graphene_mitbag_O2.txt | awk '{print $1}')
if [ "$sha_o0" != "$sha_o2" ]; then
    echo "FAIL: O0 and O2 outputs differ"
    exit 1
fi
{
    echo "-O0 == -O2 byte-identical"
    echo "sha256_O0=$sha_o0"
    echo "sha256_O2=$sha_o2"
} >> out/c99_audit.txt

python3 crosscheck.py > out/crosscheck.txt

(
    cd ../lean
    lake build
    lake env leanchecker GrapheneDirac
    lake env lean --stdin <<'EOF' > ../code/out/lean_audit.txt
import GrapheneDirac
#print axioms GrapheneDirac.weyl_en_legendre_identity
#print axioms GrapheneDirac.energy_sum_from_riesz
#print axioms GrapheneDirac.legendre_nonrel_bracket
#print axioms GrapheneDirac.quadratic_sum_from_riesz
#print axioms GrapheneDirac.energy_secant_bracket
#print axioms GrapheneDirac.phase_shift_addition_identity
#print axioms GrapheneDirac.massive_weyl_crossover_bounds
#print axioms GrapheneDirac.disk_turning_zone_bounds
#print axioms GrapheneDirac.annulus_centrifugal_upper
#print axioms GrapheneDirac.thin_annulus_single_band_exceeds_one
#print axioms GrapheneDirac.karlin_pointwise_nonpos
EOF
)

if [ "${UPDATE_SHA256SUMS:-0}" = "1" ]; then
    sha256sum cert_graphene_mitbag.c verify_c99.sh crosscheck.py run_all.sh out/cert_graphene_mitbag_O2.txt out/cert_graphene_mitbag_O0.txt out/c99_audit.txt out/crosscheck.txt out/lean_audit.txt ../lean/GrapheneDirac.lean ../lean/GrapheneDirac/Core.lean ../lean/lakefile.toml ../lean/lake-manifest.json ../lean/lean-toolchain > SHA256SUMS
else
    sha256sum -c SHA256SUMS
fi
echo "ALL PASS"
