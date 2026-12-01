#!/usr/bin/env bash
# Run on the Wahab login node after staging the data, configs and software.
# Set HOLD_INGEST=1 to take queue IDs before the environment check completes.
set -euo pipefail
cd "${CELLTRACK_JOB_ROOT:?set CELLTRACK_JOB_ROOT}"
: "${CELLTRACK_SOFTWARE:?set CELLTRACK_SOFTWARE}"
mkdir -p logs
exec 9>submission.lock
flock -x 9
common=(--parsable --array=0-2%3 --nodes=1 --account=odu --qos=normal --export=ALL)
submit() {
    local phase=$1
    shift
    local dest="logs/${phase}.jobid" id
    if [[ ! -s "$dest" ]]; then
        id=$(sbatch "${common[@]}" "$@" -J "ct_${phase}" -o "logs/${phase}-%A_%a.out" bin/full_well.sbatch "$phase")
        id=${id%%;*}
        [[ "$id" =~ ^[0-9]+$ ]]
        printf '%s\n' "$id" > "$dest.tmp"
        mv "$dest.tmp" "$dest"
    fi
    cat "$dest"
}
hold=()
if [[ ${HOLD_INGEST:-0} == 1 ]]; then hold=(--hold); fi
ingest=$(submit ingest -p timed-main -t 00:50:00 -c 6 --mem=14G "${hold[@]}")
track=$(submit track -p gpu --constraint=v100 -t 18:00:00 -c 8 --mem=76G --gres=gpu:1 --dependency="aftercorr:$ingest")
analysis=$(submit analysis -p main -t 08:00:00 -c 12 --mem=84G --dependency="aftercorr:$track")
printf 'ingest %s\ntrack %s\nanalysis %s\n' "$ingest" "$track" "$analysis"
