#!/usr/bin/env bash
# Full Milestone 1 reproducibility script for sedov-taylor-vishniac-instability-certified:
#   replay.sh [cert|sabotage|all] [OUT_DIR]
# Verifies:
#   1. Zero-libm C99 compilation (-O0, -O2, UBSan+ASan) with 0 FMA/hwsqrt/x87/libm.
#   2. Byte-identical -O0 == -O2 == UBSan+ASan certificate outputs.
#   3. 8/8 paired single-target negative-control sabotage rejections.
#   4. 60-digit independent mpmath cross-check.
#   5. 0-sorry Lean 4.36.0 kernel (lake build + AxiomsCheck + leanchecker).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PAPER_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
MODE="${1:-all}"
case "$MODE" in
  cert|sabotage|all)
    OUT_DIR="${2:-$SCRIPT_DIR/build_replay}"
    ;;
  *)
    OUT_DIR="$MODE"
    MODE="all"
    ;;
esac
mkdir -p "$OUT_DIR"

CC="${CC:-gcc}"
PYTHON="${PYTHON:-python3}"
FLAGS="-std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -mno-80387 -fno-builtin"

audit_bin() {
  local b="$1" label="$2"
  local f q x bad_sym m=0 libm=0
  f=$(objdump -d --no-show-raw-insn "$b" | awk -F'\t' 'NF>=2 && $2 ~ /^(vf(n?m)(add|sub))/ {c++} END {print c+0}')
  q=$(objdump -d --no-show-raw-insn "$b" | awk -F'\t' 'NF>=2 && $2 ~ /^(v?sqrt[sp][sd]|fsqrt)([[:space:]]|$)/ {c++} END {print c+0}')
  x=$(objdump -d --no-show-raw-insn "$b" | awk -F'\t' 'NF>=2 && $2 ~ /^(f(ld|st|add|sub|mul|div|ild|ist)[a-z0-9]*|fsin|fcos|fsincos|fptan|fpatan|fyl2x|fyl2xp1|f2xm1)([[:space:]]|$)/ {c++} END {print c+0}')
  libm=$(readelf -d "$b" | awk '/libm/{c++} END{print c+0}')
  bad_sym=$(nm -u "$b" | awk '{print $NF}' | sed 's/@.*//' | awk '!/^(__|_|(printf|fprintf|sprintf|snprintf|puts|putchar|fwrite|fflush|strcmp|strncmp|strlen|atoi|strtol|exit|abort|malloc|free|calloc|realloc|memcpy|memset|memmove)$)/')
  if [ -n "$bad_sym" ]; then
    m=$(echo "$bad_sym" | wc -l)
    echo "${label}: unexpected external symbols: $bad_sym" >&2
  fi
  echo "${label}: FMA=$f hwsqrt=$q x87=$x libm_elf=$libm bad_math_sym=$m"
  [ "$f$q$x$libm$m" = "00000" ]
}

echo "=== 1. Compiling zero-libm C99 binaries ==="
$CC $FLAGS -O2 -o "$OUT_DIR/cert_O2" "$SCRIPT_DIR/cert_sedov_vishniac.c"
$CC $FLAGS -O0 -o "$OUT_DIR/cert_O0" "$SCRIPT_DIR/cert_sedov_vishniac.c"
audit_bin "$OUT_DIR/cert_O2" "cert_O2"
audit_bin "$OUT_DIR/cert_O0" "cert_O0"

if [ "$MODE" = "cert" ]; then
  timeout 1200 "$OUT_DIR/cert_O2" > "$OUT_DIR/cert_O2.txt"
  timeout 1200 "$OUT_DIR/cert_O0" > "$OUT_DIR/cert_O0.txt"
  cmp "$OUT_DIR/cert_O0.txt" "$OUT_DIR/cert_O2.txt"
  echo "PARITY PASS: -O0 == -O2 byte-identical (sha256: $(sha256sum "$OUT_DIR/cert_O2.txt" | awk '{print $1}'))"
  exit 0
fi

if [ "$MODE" = "sabotage" ]; then
  timeout 1200 "$OUT_DIR/cert_O2" --sabotage > "$OUT_DIR/sabotage_O2.txt"
  timeout 1800 "$OUT_DIR/cert_O0" --sabotage > "$OUT_DIR/sabotage_O0.txt"
  cmp "$OUT_DIR/sabotage_O0.txt" "$OUT_DIR/sabotage_O2.txt"
  grep -qx 'Sabotage summary: 8 / 8 negative controls rejected cleanly.' "$OUT_DIR/sabotage_O2.txt"
  echo "SABOTAGE PASS: 8 / 8 (-O0 == -O2 byte-identical)"
  exit 0
fi

$CC $FLAGS -O1 -g -fsanitize=undefined,address -fno-sanitize-recover=all -o "$OUT_DIR/cert_ubsan_asan" "$SCRIPT_DIR/cert_sedov_vishniac.c"
audit_bin "$OUT_DIR/cert_ubsan_asan" "cert_ubsan_asan"

echo "=== 2. Running -O2, -O0, and UBSan+ASan parity ==="
timeout 1200 "$OUT_DIR/cert_O2" > "$OUT_DIR/cert_O2.txt"
timeout 1200 "$OUT_DIR/cert_O0" > "$OUT_DIR/cert_O0.txt"
ASAN_OPTIONS=detect_leaks=0 timeout 1800 "$OUT_DIR/cert_ubsan_asan" > "$OUT_DIR/cert_ubsan_asan.txt"

cmp "$OUT_DIR/cert_O0.txt" "$OUT_DIR/cert_O2.txt"
cmp "$OUT_DIR/cert_O2.txt" "$OUT_DIR/cert_ubsan_asan.txt"
cmp "$OUT_DIR/cert_O2.txt" "$PAPER_DIR/results/cert_O2.txt"
echo "PARITY PASS: -O0 == -O2 == UBSan+ASan == archived byte-identical (sha256: $(sha256sum "$OUT_DIR/cert_O2.txt" | awk '{print $1}'))"

echo "=== 3. Running paired control + 8-target sabotage suite ==="
timeout 1200 "$OUT_DIR/cert_O2" --sabotage > "$OUT_DIR/sabotage_O2.txt"
timeout 1800 "$OUT_DIR/cert_O0" --sabotage > "$OUT_DIR/sabotage_O0.txt"
cmp "$OUT_DIR/sabotage_O0.txt" "$OUT_DIR/sabotage_O2.txt"
cmp "$OUT_DIR/sabotage_O2.txt" "$PAPER_DIR/results/sabotage_O2.txt"
grep -qx 'Sabotage summary: 8 / 8 negative controls rejected cleanly.' "$OUT_DIR/sabotage_O2.txt"
echo "SABOTAGE PASS: 8 / 8 (-O0 == -O2 == archived byte-identical)"

echo "=== 4. Running 60-digit mpmath cross-check ==="
$PYTHON -B "$SCRIPT_DIR/mpmath_crosscheck.py" > "$OUT_DIR/mpmath_crosscheck.txt"
cmp "$OUT_DIR/mpmath_crosscheck.txt" "$PAPER_DIR/results/mpmath_crosscheck.txt"
tail -n 1 "$OUT_DIR/mpmath_crosscheck.txt" | grep -qx 'ALL 60-DIGIT MPMATH CROSS-CHECKS PASSED'
echo "MPMATH PASS"

echo "=== 5. Building & checking 0-sorry Lean 4.36.0 kernel ==="
command -v lake >/dev/null 2>&1 || { echo "FAIL: lake not found" >&2; exit 1; }
LEANCHECKER="${LEANCHECKER:-$(dirname "$(command -v lake)")/../toolchains/leanprover--lean4---v4.36.0/bin/leanchecker}"
[ -x "$LEANCHECKER" ] || { echo "FAIL: leanchecker not found at $LEANCHECKER" >&2; exit 1; }
(cd "$PAPER_DIR/lean" && lake build && lake env lean AxiomsCheck.lean && lake env "$LEANCHECKER" SedovVishniac)
echo "LEAN PASS"
