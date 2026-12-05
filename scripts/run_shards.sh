#!/usr/bin/env bash
# Run the canonical partitions for the selected core sizes, or all sizes 0..15.
# Example: JOBS=4 scripts/run_shards.sh 5 6
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
export P20_RUNNER="$script_dir/run_shard.py"
export OUTDIR="${OUTDIR:-rerun}"
export WORKER="${WORKER:-./build/census}"
export GENPOSETG="${GENPOSETG:-./build/nauty2_8_9/genposetg}"
jobs=${JOBS:-1}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || { echo "JOBS must be a positive integer" >&2; exit 2; }

python3 - "$script_dir" "$@" <<'PY' |
import sys
sys.path.insert(0, sys.argv[1])
from verify_residue_table import PARTS
sizes = [int(s) for s in sys.argv[2:]] or list(range(len(PARTS)))
if len(set(sizes)) != len(sizes) or any(m < 0 or m >= len(PARTS) for m in sizes):
    raise SystemExit('Choose each core size at most once, in the range 0..15')
for m in sizes:
    for i in range(PARTS[m]):
        print(m, i)
PY
xargs -n 2 -P "$jobs" sh -c '
    [ "$#" -eq 0 ] && exit 0
    exec python3 "$P20_RUNNER" "$1" "$2" "$OUTDIR" --worker "$WORKER" --generator "$GENPOSETG"
' shard
