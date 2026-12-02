#!/usr/bin/env bash
# Headless, memory-capped launcher for dmgj_run (model 512 fits 6 GB; model 1024 needs about 12 GB).
# Usage: ./dmgj_batch.sh <name> [MATLAB-syntax name/value args]
#   ./dmgj_batch.sh dmgj
#   ./dmgj_batch.sh big "'dm.nact',96,'dm.grid_per_act',3,'model_size',1024"
#   DMGJ_MEMMAX=12G ./dmgj_batch.sh big "'dm.nact',96,'model_size',1024"
set -u
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
name="${1:?usage: dmgj_batch.sh <name> [args]}"; shift || true
args="$*"
mkdir -p "$here/runs/$name"
log="$here/runs/$name/${name}_batch.log"
# diary + exit(0): a matlab -batch with the mex loaded can drop the tail of its log, and hangs at exit without exit(0)
call="diary('$log'); try, dmgj_run('name','$name'${args:+, $args}); catch e, disp(getReport(e,'extended','hyperlinks','off')); diary off; exit(1); end, diary off; exit(0);"
cd "$here"
echo "[dmgj_batch] dmgj_run('name','$name'${args:+, $args})  (MemoryMax=${DMGJ_MEMMAX:-6G})"
if command -v systemd-run >/dev/null 2>&1; then
    systemd-run --user --scope -q -p MemoryMax="${DMGJ_MEMMAX:-6G}" -p MemorySwapMax=0 matlab -batch "$call" >/dev/null 2>&1
else
    matlab -batch "$call" >/dev/null 2>&1
fi
rc=$?
echo "[dmgj_batch] exit $rc; report: runs/$name/${name}_report.txt"
exit $rc
