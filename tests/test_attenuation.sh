#!/usr/bin/env bash
set -euo pipefail

toolkit=$(cd "$(dirname "$0")/.." && pwd)
cd "$toolkit/.."
raw="$toolkit/tests/raw_counts_test.csv"
test_dir=$(mktemp -d)
trap 'rm -f "$test_dir/base.root" "$test_dir/corrected.root" "$test_dir/input.csv" "$test_dir/protected.root" "$test_dir/log"; rmdir "$test_dir"' EXIT

capsules="$toolkit/tests/capsules_test.csv"
positions="$toolkit/tests/positions_test.csv"
coefficients="$toolkit/tests/attenuation_test.csv"
exposure="$toolkit/tests/source_exposure_test.csv"
"$toolkit/bin/make_eff_curves" --raw "$raw" --debug --source-info "$exposure" --output "$test_dir/base.root"
"$toolkit/bin/make_eff_curves" --raw "$raw" --debug --source-info "$exposure" --capsules "$capsules" \
    --detector-positions "$positions" --attenuation-coefficients "$coefficients" --output "$test_dir/corrected.root"
"$toolkit/bin/check_attenuation" "$test_dir/base.root" "$test_dir/corrected.root"

printf 'original output\n' >"$test_dir/protected.root"
if "$toolkit/bin/make_eff_curves" --raw "$raw" --capsules "$capsules" --output "$test_dir/protected.root" >"$test_dir/log" 2>&1; then
    echo "Expected failure for incomplete attenuation options" >&2; exit 1
fi
grep -q 'Attenuation requires' "$test_dir/log"
grep -qx 'original output' "$test_dir/protected.root"

printf 'material,energy_keV,mass_attenuation_cm2_g\ntest,100,0.4\ntest,200,0.2\n' >"$test_dir/input.csv"
if printf 'y\n' | "$toolkit/bin/make_eff_curves" --raw "$raw" --capsules "$capsules" --detector-positions "$positions" \
    --attenuation-coefficients "$test_dir/input.csv" --output "$test_dir/protected.root" >"$test_dir/log" 2>&1; then
    echo "Expected failure for coefficient extrapolation" >&2; exit 1
fi
grep -q 'outside table' "$test_dir/log"
grep -qx 'original output' "$test_dir/protected.root"

sed '/^C5,/d' "$positions" >"$test_dir/input.csv"
if printf 'y\n' | "$toolkit/bin/make_eff_curves" --raw "$raw" --capsules "$capsules" --detector-positions "$test_dir/input.csv" \
    --attenuation-coefficients "$coefficients" --output "$test_dir/protected.root" >"$test_dir/log" 2>&1; then
    echo "Expected failure for missing detector position" >&2; exit 1
fi
grep -q 'Missing position for detector C5' "$test_dir/log"
grep -qx 'original output' "$test_dir/protected.root"

printf 'material,energy_keV,mass_attenuation_cm2_g\ntest,100,0.4\ntest,100,0.2\n' >"$test_dir/input.csv"
if printf 'y\n' | "$toolkit/bin/make_eff_curves" --raw "$raw" --capsules "$capsules" --detector-positions "$positions" \
    --attenuation-coefficients "$test_dir/input.csv" --output "$test_dir/protected.root" >"$test_dir/log" 2>&1; then
    echo "Expected failure for duplicate attenuation energy" >&2; exit 1
fi
grep -q 'Duplicate energy .* for attenuation material test' "$test_dir/log"
grep -qx 'original output' "$test_dir/protected.root"

if "$toolkit/bin/make_eff_curves" --raw "$raw" --capsules "$capsules" --detector-positions "$positions" \
    --attenuation-coefficients "$test_dir/input.csv" --output "$test_dir/input.csv" >"$test_dir/log" 2>&1; then
    echo "Expected refusal to overwrite attenuation input" >&2; exit 1
fi
grep -q 'Output must not overwrite an input file' "$test_dir/log"
grep -qx 'test,100,0.4' "$test_dir/input.csv"
echo 'Attenuation input validation checks passed'
