#!/usr/bin/env bash
# From the repository with its Python environment active. Input is the directory of raw well TIFFs.
set -euo pipefail
data=$(realpath "${1:?supply the directory containing well_A1_stack.tif}")
cd "$(git rev-parse --show-toplevel)"
repo=$PWD
audit="$repo/docs/tracking-audit"
out="$repo/outputs/review"
baseline=28732baf29e72bb2b855734477a6edfbd628f338
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 POLARS_MAX_THREADS=2
mkdir -p "$out/archives" "$out/baseline"
git archive "$baseline" celltrack configs | tar -x -C "$out/baseline"
for clip in early late; do
    archive="$out/archives/$clip.zip"
    if [[ ! -f "$archive" ]]; then
        curl --fail --location --retry 2 "https://github.com/dushanw/celltrack-dynamics/releases/download/demo-v1/celltrack_demo_A1_${clip}.zip" -o "$archive.part"
        mv "$archive.part" "$archive"
    fi
    if [[ "$clip" == early ]]; then digest=4b5d951881b7c1a508149ef44cf64d8c0ec8f4b07df9037dc6eecc357be09a87
    else digest=e85d1cc919c649cc29524bb50f75c6742de1da7c8e03ab50f1066c9a1adee25a
    fi
    printf '%s  %s\n' "$digest" "$archive" | sha256sum -c -
    unzip -oq "$archive" -d "$out/archives/$clip"
    dir="$out/$clip"
    python "$audit/prepare_excerpt.py" "$out/archives/$clip" "$dir"
    python -m celltrack.segment --config "$dir/config.yaml" features --workers 3
    python - "$dir" <<'PY'
import sys, yaml
from pathlib import Path
p = Path(sys.argv[1])
c = yaml.safe_load((p/"config.yaml").read_text())
c["paths"]["tracks_dir"] = str(p / "old_tracks")
(p/"old_config.yaml").write_text(yaml.safe_dump(c))
PY
    for version in old new; do
        (
            if [[ "$version" == old ]]; then cd "$out/baseline"; cfg="$dir/old_config.yaml"
            else cfg="$dir/config.yaml"
            fi
            python -m celltrack.track hoct --device cpu --config "$cfg" --chunk 24 --name hoct
            python -m celltrack.track hoct --device cpu --config "$cfg" --chunk 24 --name hoct --reverse
        )
    done
    python -m celltrack.validate reverse_full --config "$dir/config.yaml" --name hoct
    python -m celltrack.validate bookkeeping --config "$dir/config.yaml" --name hoct
    python -m celltrack.pipeline --config "$dir/config.yaml" --skip features track compare validate view --compare-frames 0
    python -m celltrack.view --config "$dir/config.yaml" export-web --name hoct --crop 0 0 384 --start 0 --stop 56 --quality 76 --tag "A1_$clip" --source "A1 $clip" --out "$out/web-data"
done
python "$audit/review_excerpts.py" "$out" "$data/well_A1_stack.tif"
python "$audit/package_viewer.py" "$out/web-data" "$out/archives"
