# Known-answer benchmark

The plate has no labeled tracks, so every quality number computed on it is a consistency check. This
benchmark supplies the missing piece on movies where the answer is known: real cells, scripted motion.

## How the movies are made

`python -m celltrack.synth make` cuts isolated cells (pixels, halo and all) out of the first hours of a
real well, pastes them onto that well's own background and moves each one along a random walk with a
chosen step length. Cells repel softly, so they touch but do not pass through each other; they rotate
slowly, change shape now and then (a different real crop) and enter and leave through an invisible
margin. The true position and identity of every cell in every frame is saved next to the movie.

Nine conditions: about 40, 120 and 240 cells in a 448 µm field (200, 640 and 1,240 cells/mm²) times a
median step of about 3, 9 and 20 µm per frame, the range from Cell-Tak to Rapamycin wells. Each movie has
48 frames, so one chunk join of the linker falls inside it.

## What is run and scored

`celltrack/benchmark/run_benchmark.py` runs the unmodified pipeline on each movie: ingest, Cellpose-SAM,
features, HOCT forward and reversed, the reverse-agreement check and the state table. With
`--baseline-code` it repeats linking, reverse check and states with an export of the October code
(`git archive 28732ba`) on the same masks.

`celltrack/benchmark/score.py` then compares with truth:

| Quantity | Definition |
|---|---|
| Detection recall, precision | One-to-one matching of detected to true centroids within 6 µm, frame by frame |
| Link precision | Share of one-frame links whose two ends are matched to the same true cell (a link with an unmatched end counts as wrong) |
| Link recall | Share of true consecutive positions of a cell that the pipeline linked correctly |
| Reverse agrees, disagrees | The same precision, separately for links the reversed pass agrees with and disagrees with |
| Supported step | The pipeline's own rule: the reversed pass agrees, the linker weight is at least 0.5 and the step is an adjacent within-track step |
| Step ratio | Median one-frame step from tracks divided by the true median step; also for supported links only |
| Displacement over 4 frames | Mean squared displacement along tracks over 10 min divided by the true value |
| Raw-image readouts | Image turnover and the Fourier median step from the same pixels |

`celltrack/benchmark/raw_readouts.py` tests the two raw-image readouts alone on full 3,072 px fields with
30, 300 and 3,000 cells moving identically, which is the "same number for 10 or 1,000 cells" question.

Objects within 12 µm of the field edge are ignored on both sides.

## What the benchmark is not

It is easier than the real movies. Cells start well separated instead of clustered, keep their
brightness, never divide or die, and move as weakly persistent random walkers. Two settings differ from
a real well because the movie is only 2 h long: the background is the 64 px-smoothed temporal median and
the static-object mask is off. Accuracy on real wells at the same step length and density is therefore probably lower, but it has not
been measured, and the benchmark is not a bound on it. All numbers are conditional on this way of
rendering the movies and on the 6 µm matching tolerance.

## Results

Nine movies, current code (`benchmark_summary.csv`; the October code on the same masks is in the same file).

| Cells/mm² | Median step, µm | Step ÷ spacing | Detection recall | Link precision | Supported steps correct | Reverse disagrees: correct | Median step ÷ truth | 10 min displacement² ÷ truth |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 207 | 3.1 | 0.09 | 0.95 | 0.98 | 0.98 | 0.33 | 1.04 | 1.19 |
| 569 | 2.9 | 0.14 | 0.94 | 0.97 | 0.97 | 0.15 | 1.08 | 1.05 |
| 1,174 | 3.0 | 0.19 | 0.96 | 0.97 | 0.98 | 0.45 | 1.07 | 1.06 |
| 197 | 10.7 | 0.30 | 0.92 | 0.96 | 0.97 | 0.59 | 1.00 | 1.10 |
| 636 | 9.2 | 0.48 | 0.95 | 0.89 | 0.92 | 0.40 | 0.98 | 0.83 |
| 187 | 19.7 | 0.53 | 0.91 | 0.85 | 0.91 | 0.38 | 0.95 | 0.86 |
| 1,193 | 9.0 | 0.62 | 0.95 | 0.84 | 0.88 | 0.44 | 0.95 | 0.67 |
| 612 | 18.5 | 0.99 | 0.96 | 0.65 | 0.74 | 0.34 | 0.84 | 0.47 |
| 1,189 | 19.1 | 1.37 | 0.95 | 0.47 | 0.57 | 0.23 | 0.71 | 0.29 |

What the table says:

- Link precision falls with the ratio of step to neighbor distance, from 97–98% when the step is under a
  fifth of the spacing to 47% when it exceeds it.
- The supported-step rule separates mostly right from mostly wrong links, but a supported step is not a
  correct one: 57–74% are correct in the two hardest movies.
- The seam fix restored coverage. On identical masks the supported share rose by 1.4 to 2.9 percentage
  points in every movie while the precision of supported steps changed by less than 0.3 points.
- The median step from all links is within 8% of truth until the step passes about half the spacing and
  reads up to 29% low beyond. Restricting to supported steps lowers it further.
- The squared displacement over 10 min ranges from 119% of truth (slow, sparse) to 29% (fast, dense). The
  plate shows a drop of similar size with seeding density; there, biology and tracking are confounded.

Raw-image readouts on full fields, same motion at three cell counts (`raw_readout_truth.csv`, two seeds):

| Median step | Image turnover, 30 / 300 / 3,000 cells | Fourier step ÷ truth, 30 / 300 / 3,000 cells |
|---|---|---|
| about 3 µm | 0.23 / 0.29 / 0.41 | 1.11 / 0.57 / 0.66 |
| about 9 µm | 0.42 / 0.59 / 0.68 | 1.07 / 0.96 / 1.03 |
| about 21 µm | 0.64 / 0.80 / 0.86 | 1.02 / 1.02 / 1.00 |

The Fourier median step is within 7% in the tested 9 and 20 µm cases at every count. At 3 µm its bias
changes sign with count. Image turnover rises with cell count for identical motion.

`plate_benchmark_lookup.csv` attaches to each real well the benchmark values at that well's step-to-spacing
ratio. They are reference values from a simulation, not estimates of accuracy on the plate: 47 of 48 wells
lie inside the simulated range, 32 of them at a ratio where benchmark link precision was 90% or more, and
the two Rapamycin wells below 80%.

## The two detection settings on one field of every well

`celltrack/benchmark/plate_fields.py` runs the current code end to end on the central 512 px (256 µm) field of each of the
48 wells for movie frames 144 to 199 (hours 6.0 to 8.3), once with the October detection settings (2 px background,
detections on the static-object mask dropped) and once with the corrected ones (64 px background, mask not applied).
Background and static-object map come from the whole 24 h of the surrounding 1,024 px. The protocol is the one of the
[three-well comparison](../tracking-audit/three-well-rerun/README.md); only the list of wells differs.

`plate_fields.csv` has exactly 96 rows (48 wells × 2 settings) and a `status` column. 94 arms finished with
measurements. Two arms, C5 and D5 with the October settings, kept no object in any of the 56 frames; they are recorded
as zero detections with speed missing.

| Wells | Objects per frame, October settings → corrected (mean per well) |
|---|---|
| No coating (6) | 25.5 → 25.3 |
| Collagen (6) | 26.8 → 27.4 |
| anti-CD3 (6) | 28.2 → 28.3 |
| Retronectin (6) | 26.6 → 27.5 |
| Cell-Tak (6) | 30.0 → 35.2 |
| PDL (6) | 17.8 → 30.8 |
| Drug wells (10) | 21.4 → 21.6 |
| Co-culture (2) | 7.0 → 8.0 |

Change is measured as the absolute difference divided by the larger of the two median counts, because two October
counts are zero. Eight wells change by more than 20%, all on PDL or Cell-Tak: C5 0 → 14, D5 0 → 14, E5 1 → 25.5,
F5 1 → 6, H5 39 → 58, C2 10 → 13, D2 9 → 15, F2 12 → 24. The next largest is A5 (2HC), 16 → 19.5, which is 17.9% by this
rule and 21.9% relative to the October count. In the 35 wells whose counts stay within 10% the median step speed
differs by 0.9% between the two settings (largest difference 13.6%). Measured steps over the 48 fields: 57,802 → 64,321.

`plate_fields_review.jpg` (made by `celltrack/benchmark/plate_fields_review.py`) shows acquisition frame 172 of each of the
eight wells; the counts printed on it are for that frame, not the 56-frame medians of the table. Objects found under both settings are outlined in green, objects found only under the corrected settings in
magenta (at least half of the object covered decides, so a shifted boundary or a split cluster can change the colour).
By eye the added objects are cells or groups of cells; C5, D5 and E5 have no object under the October settings in that
frame. One frame per well was reviewed and nothing has been labeled.

![The eight fields that change most](plate_fields_review.jpg)

A field is 1/36 of the imaged field of view and 2.3 h of the 24 h. The table shows where the two settings matter. It
does not replace whole-field tables.

## Whole fields in six-hour windows, all 48 wells

**Status of the tables in this version: interim.** Hours 6 to 12: 19 of 48 wells; hours 18 to 24: 8 of 48 wells. A window is reported at plate level only when all 48 wells are resolved; until then the rows are labelled snapshots.

`celltrack/benchmark/plate_window.py` re-runs one six-hour window (144 frames) of every well on the full 3,072 px field of
view with the current code and the corrected detection settings, and `celltrack/benchmark/plate_window_report.py` sets the
result beside the archived October rows of the same hours. This is the plate-wide run of the fixed workflow.

What is the same as a full 24 h run, and what is not:

- Preprocessing is the one of the full movie. The temporal-median background and the static-object map are estimated
  from all 576 frames; then the window is cut out. The background is the temporal median after a 2 px prefilter,
  smoothed with a 64 px Gaussian; the static-object mask is computed and stored but not applied to detections.
- Segmentation (Cellpose-SAM), features, HOCT forward and reversed, the reverse check, states, motility, transitions and
  the proximity screen are run on the 144 frames exactly as on a whole movie.
- Each window is an independent movie. A track ends at the window edge, so nothing that needs a track to cross an edge
  is available: no per-track path over 24 h, no dwell times or event counts summed over windows, no long-lag MSD. Windows
  are reported side by side and are never pooled into a 24 h table.
- State fractions use the archived speed cut-offs (`docs/plate-analysis/plate_thresholds.json`), because fractions under
  different cut-offs cannot be compared.

Where it ran. Ingest was done on the workstation for all wells. Segmentation and linking were shared between the
workstation (two TITAN RTX) and the Wahab cluster (V100), through a queue with one claim file per well and stage; the
cluster received the flattened window (about 1 GB per well) and returned finished wells, which were verified against
their checksums and counts before being published. `WAHAB_VERIFIED_LOCAL.json` in a well folder marks a returned well.
Every well of a window has the same settings hash in `stages/run_key.json`; the report stops if they differ. The two GPU types gave the same masks where this was checked: for E1 hours 6 to 12 the window segmented on the
workstation and the same frames of the uninterrupted run segmented on the cluster have identical label images in all
144 frames.

Is a window a fair stand-in for the same hours of an uninterrupted run? We compared six independently linked six-hour
windows in three wells with the corresponding hours of their 576-frame graphs. At 18–24 h, E1 and E5 reused full-run
masks and A6 was independently segmented. At 6–12 h, all three were independently segmented. A6 ran on Wahab and E1 and E5 on the workstation. All 144 flattened images and all 144 label images matched their full-run counterparts in each comparison.
[Three-well rerun](../tracking-audit/three-well-rerun/README.md)

The window solves recovered 99.5% to 99.9% of the uninterrupted forward edges with both endpoints inside the window.
At 18–24 h, recovery was 99.89% for A6, 99.51% for E1 and 99.93% for E5. At 6–12 h, it was 99.59% for E1, 99.82% for A6 and 99.93% for E5. Uninterrupted forward edges missing from the window solve accounted for 0.17% to 1.51% of edges in the 24-frame
blocks next to a cut and 0% to 0.32% elsewhere. In the A6 interior window, all 114 missing forward edges were in the
two cut-adjacent blocks. The table also records edges unique to the window solve. These are six comparisons in three
wells. [Window link comparison](../tracking-audit/three-well-rerun/window_link_comparison.csv)

Tables (one row per window and well; a window's rows are replaced when the report is run again):

| File | Content |
|---|---|
| `plate_window_comparison.csv` | Status of all 48 wells and, for finished wells, 17 per-well numbers from the October table and from the re-run |
| `plate_window_tracklets.csv` | Per-well digest of the tracklets: how many, duration, path, net displacement, mean speed, reverse support |
| `plate_window_proximity.csv` | The size-only proximity screen of every well, with median object area and the large fraction among small and large tracklets |
| `plate_window_subfields.csv` | Median step speed in random sub-fields holding about 10, 30, 100 or 300 cells, relative to the whole field (`plate_window_subfields.py`) |
| `docs/benchmark/metric_scorecard_<window>*.csv` | The four plate-design screens on the October rows and on the re-run rows of that window |

How to read them:

- October against re-run is the same wells and hours through two workflows. Detection settings, the linking fixes and
  the definition of a measured step all differ. A per-well number that keeps its value and its order of wells is robust
  to these choices; one that moves is sensitive to them. Neither case says which value is right.
- The 46 Jurkat-only wells give the background screen-positive fraction of the proximity screen. A small-object tracklet
  is screen-positive when it lies within 2 µm of the same large tracklet in two consecutive observations. The screen
  knows object size and nothing else, the size cut-offs lie inside the Jurkat size range, and two Jurkat cells can truly
  sit together, so Jurkat-only wells are screen-positive too. They are the negative control for reading a size-only
  proximity event as tumor contact; compare a co-culture well with the Jurkat-only wells of the same window. These are
  tracklets, not labeled cells.
  The stored `large_share_of_tracklets` is large divided by small plus large. Tracklets in the intermediate size band are excluded from that share. Screen positivity uses eligible small tracklets as its denominator. Each must have at least three interior observations and at least one consecutive pair.
- `plate_window_subfields.csv` asks how the tracked median step speed of a square crop compares with its whole field.
  The tracks were linked on the whole field: nothing is re-tracked on the crop, no raw-image readout is cropped, and a
  crop keeps the density of its well. Half the distance between the 5th and the 95th percentile (the 90% range
  half-width) is the empirical spread of crops. It is not a confidence interval and the range is not centred on the
  whole-field value. The reference draws whole tracklets at the same nominal sampling fraction; it differs from the crops in
  actual count, in which parts of a tracklet are used and in the treatment of the field edge.
- Plate-level statements (the comparison across wells, the scorecards) are made for a window only when all 48 wells are
  resolved, that is finished or recorded as having no detections. Until then the tables are snapshots with a status row
  for every well.

## Reproducing

The GPU environment used for this benchmark sometimes exited with signal 11 during HOCT interpreter shutdown after reporting a successful GEFF write. A local wrapper accepted exit 139 only when that save message was present. The pipeline then reopened each output graph to produce the scored track tables. The real E5, A6 and E1 matched-field comparison used a separate HOCT CPU installation with native zero exits. [Matched-field execution details](../tracking-audit/three-well-rerun/README.md)

```bash
october_code=$(mktemp -d)
git archive 28732ba | tar -x -C "$october_code"          # optional: the October linker for comparison
python celltrack/benchmark/run_benchmark.py --stack /path/well_E1_stack.tif --out outputs/benchmark \
    --baseline-code "$october_code"
python celltrack/benchmark/score.py outputs/benchmark --out docs/benchmark
python celltrack/benchmark/raw_readouts.py --stack /path/well_E1_stack.tif --out docs/benchmark
python celltrack/benchmark/apply_to_plate.py
python celltrack/benchmark/make_panel.py outputs/benchmark/n120_s22 --stack /path/well_E1_stack.tif

# one six-hour window of every well on the whole field (several workers can share one output folder)
python celltrack/benchmark/plate_window.py /path/with/stacks outputs/plate-window --wells $(echo {A..H}{1..6}) \
    --start 144 --stop 288 --gpu-python /path/gpu-env/bin/python --phase all --link-jobs 6
python celltrack/benchmark/plate_window_report.py outputs/plate-window --platemap /path/plate_map.xlsx --window 6-12h
python celltrack/benchmark/plate_window_subfields.py outputs/plate-window --window 6-12h
```

One condition takes about seven minutes on one GPU (Cellpose-SAM two minutes, each HOCT pass one minute).
