#!/usr/bin/env bash
# Submit as three small corresponding arrays for ingest, GPU work and analysis.
set -euo pipefail
phase=${1:?ingest, track, or analysis}
job_root=${CELLTRACK_JOB_ROOT:?set CELLTRACK_JOB_ROOT}
software=${CELLTRACK_SOFTWARE:?set CELLTRACK_SOFTWARE}
wells=(well_E5 well_A6 well_E1)
well=${wells[${SLURM_ARRAY_TASK_ID:?}]}
out="$job_root/results/$well"
cfg="$job_root/configs/$well.yaml"
mkdir -p "$out" "$job_root/logs" "$out/stages"
module load python3/2026.0-py312
export CELLPOSE_LOCAL_MODELS_PATH="$software" HOCT_CACHE_DIR="$software"
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 POLARS_MAX_THREADS=2
export MPLCONFIGDIR="$out/matplotlib-cache" NUMBA_CACHE_DIR="$out/numba-cache"
export APPTAINERENV_CELLPOSE_LOCAL_MODELS_PATH="$CELLPOSE_LOCAL_MODELS_PATH"
export APPTAINERENV_HOCT_CACHE_DIR="$HOCT_CACHE_DIR"
mkdir -p "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR"
cd "$software/source"
py=(crun -p "$software/env" python)
stage() {
    local tag=$1
    shift
    if [[ ! -f "$out/stages/$tag.ok" ]]; then
        echo "$(date -Iseconds) $well $tag starts"
        "$@" > "$out/stages/$tag.log" 2>&1
        touch "$out/stages/$tag.ok"
    fi
}
echo "$(date -Iseconds) $well $phase on $(hostname), job $SLURM_JOB_ID, array task $SLURM_ARRAY_TASK_ID"
case "$phase" in
    ingest)
        stage ingest "${py[@]}" -m celltrack.ingest --config "$cfg"
        ;;
    track)
        "${py[@]}" -c 'import torch; assert torch.cuda.is_available() and torch.cuda.device_count() >= 1; print(torch.cuda.get_device_name(),torch.cuda.get_device_capability())'
        stage segment "${py[@]}" -m celltrack.segment --config "$cfg" run
        stage features "${py[@]}" -m celltrack.segment --config "$cfg" features --workers 6
        for direction in forward reverse; do
            flags=()
            if [[ "$direction" == reverse ]]; then flags+=(--reverse); fi
            stage "$direction" "${py[@]}" -m celltrack.track hoct --config "$cfg" --name hoct --chunk 24 --jobs 2 --device cuda "${flags[@]}"
        done
        ;;
    analysis)
        stage reverse_full "${py[@]}" -m celltrack.validate reverse_full --config "$cfg" --name hoct
        stage bookkeeping "${py[@]}" -m celltrack.validate bookkeeping --config "$cfg" --name hoct
        stage validation "${py[@]}" -m celltrack.validate all --config "$cfg" --name hoct --crop 1280 1280 512
        stage states "${py[@]}" -m celltrack.states --config "$cfg" --name hoct
        stage motility "${py[@]}" -m celltrack.motility --config "$cfg" --name hoct
        stage transition "${py[@]}" -m celltrack.transition --config "$cfg" --name hoct
        stage proximity "${py[@]}" -m celltrack.proximity --config "$cfg" --name hoct
        stage movie "${py[@]}" -m celltrack.view --config "$cfg" movie --name hoct --crop 1280 1280 512 --start 144 --stop 200 --fps 8
        stage web "${py[@]}" -m celltrack.view --config "$cfg" export-web --name hoct --crop 1280 1280 512 --start 144 --stop 200 --out "$out/qc/web" --tag "$well" --label "$well revised"
        "${py[@]}" "$job_root/bin/summarize_full.py" "$out" "$job_root/configs/archived_thresholds.json"
        date -Iseconds > "$out/DONE"
        ;;
    *) echo "unknown phase $phase" >&2; exit 2 ;;
esac
echo "$(date -Iseconds) $well $phase complete"
