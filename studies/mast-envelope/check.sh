#!/usr/bin/env bash
# Reproduce from any directory, without modifying the checked-in certificates.
set -euo pipefail
export CUDA_VISIBLE_DEVICES=""
cd "$(dirname "$0")/../.."
study=studies/mast-envelope
old=studies/fcc-end-tube-clearance
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

flags=(-std=c11 -O3 -Wall -Wextra -Werror)
gcc "${flags[@]}" c/mast_cert_verify.c -o "$work/verify"
gcc "${flags[@]}" -fsanitize=address,undefined -fno-sanitize-recover=all \
    -fno-omit-frame-pointer -no-pie c/mast_cert_verify.c -o "$work/sanitized"

run_suite() {
    python3 "$@" verify.py
    python3 "$@" -m unittest discover -s tests
    python3 "$@" "$old/fcc_end_tube_clearance.py"
    python3 "$@" "$old/test_fcc_end_tube_clearance_r5.py"
    python3 "$@" "$study/mast.py"
    for cert in "$study"/certificates/*.cert; do
        sed '/^axis /q' "$cert" > "$work/header"
        python3 "$@" "$study/mast.py" --export "$work/header" > "$work/out"
        cmp "$cert" "$work/out"
        python3 "$@" "$study/mast.py" --check "$work/out"
    done
    python3 "$@" "$study/mutations.py" "$work/verify"
}

run_suite -I -B > "$work/normal"
run_suite -I -O -B > "$work/optimized"
run_suite -I -B -W error > "$work/warnings"
cmp "$work/normal" "$work/optimized"
cmp "$work/normal" "$work/warnings"
cat "$work/normal"
printf 'PASS identical stdout across three isolated Python runs\n'
python3 -I -B -W error "$study/mutations.py" "$work/sanitized"
printf 'PASS ASan and UBSan\n'
