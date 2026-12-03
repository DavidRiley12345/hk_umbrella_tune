#!/usr/bin/env bash
set -eo pipefail
work=$1
fit=$2
case "$fit" in
    dcp_m1601|dcp_zero|dcp_p1601) ;;
    *) echo "Invalid fit: $fit" >&2; exit 2 ;;
esac
source "$work/setup_runtime.sh"
cd "$work/results/$fit"
if test -e umbrella_final300k.root || test -e "$work/status/$fit.json"; then
    echo "Refusing to overwrite an existing attempt for $fit" >&2
    exit 1
fi
trap 'code=$?; printf "{\"fit\":\"%s\",\"exit_code\":%d,\"success\":false}\n" "$fit" "$code" > "$work/status/$fit.json"; exit "$code"' ERR
test -r "$MaCh3_ROOT/version.h"
echo "Starting $fit on $(hostname) at $(date -Is), OMP_NUM_THREADS=$OMP_NUM_THREADS"
"$work/build/UmbrellaSolver" "$work/config/$fit.yaml"
python3 "$work/validate_output.py" "$work" "$fit"
