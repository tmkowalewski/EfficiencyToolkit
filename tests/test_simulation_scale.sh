#!/usr/bin/env bash
set -euo pipefail

toolkit=$(cd "$(dirname "$0")/.." && pwd)
cd "$toolkit/.."
raw="$toolkit/tests/raw_counts_test.csv"
test_dir=$(mktemp -d)
trap 'rm -f "$test_dir/clover.root" "$test_dir/cebr.root" "$test_dir/raw.csv" "$test_dir/simulation.csv" "$test_dir/exposure.csv"; rmdir "$test_dir"' EXIT

"$toolkit/bin/make_eff_curves" --raw "$raw" --debug --source-info "$toolkit/tests/source_exposure_test.csv" --output "$test_dir/clover.root"
cat >"$test_dir/raw.csv" <<'EOF'
Gamma Energy (keV),Energy Unc. (keV),Intensity (%),σ(I) (%),Source,B,B Unc.
300,0.1,50,1,source,1500,30
500,0.1,50,1,source,2500,40
1000,0.1,50,1,source,1000,20
EOF
cat >"$test_dir/simulation.csv" <<'EOF'
energy,detector,area_type,efficiency,efficiency_error
200,B,single,0.01,0.001
400,B,single,0.03,0.002
600,B,single,0.04,0.003
1200,B,single,0.01,0.001
EOF
cat >"$test_dir/exposure.csv" <<'EOF'
source,activity_bq,activity_uncertainty_bq,elapsed_time_s,live_fraction,live_fraction_uncertainty,status
source,1000,10,100,0.9,0.01,measured
EOF
"$toolkit/bin/make_eff_curves" --debug --raw "$test_dir/raw.csv" --simulation "$test_dir/simulation.csv" \
    --source-info "$test_dir/exposure.csv" --output "$test_dir/cebr.root"
"$toolkit/bin/check_simulation_scale" "$test_dir/clover.root" "$test_dir/cebr.root"
