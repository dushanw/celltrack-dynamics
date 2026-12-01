# E5, A6 and E1 follow-up

This run follows a PDL well, a tumour coculture and their same-total-seeding uncoated control from raw phase through segmentation, two HOCT directions, motion, proximity and visual QC. The matched measurements use the tracking code at `7d54c17`. The full-well worker also includes the empty-span guard at `cc27415`; it was installed before linking began. Forward and reverse A1 outputs on the populated control agree row-for-row with the earlier code. The local and full-well QC movie renderer uses `19d51fb`, which cuts trails at missing frames and keeps empty windows visible. Input TIFF digests are in [tiffs.sha256](tiffs.sha256).

## Matched central fields

Both settings see the same central 512 × 512 px field (movie x and y start at 1280) over frames 144–199. This is 56 observations beginning 6 hours into each acquisition. The incoming steps span 2.5 min. To retain realistic illumination and artifact history, ingestion estimates the temporal median over the full 24 h in the surrounding 1024 px field before the spatial and temporal crop. Every arm gets new Cellpose masks, forward and reverse HOCT graphs, states, motility reports, a proximity screen and a QC movie.

Both rerun arms first smooth the temporal median with a 2 px Gaussian. The standard arm then applies the configured 2 px background smoother and rejects objects touching the automatic artifact mask. The retain-static arm applies the configured 64 px smoother and keeps those objects. Their comparison measures the effect of changing both settings. The original [four-way segmentation experiment](../segmentation_check.csv) isolates their individual effects at frame 144.

All six matched runs passed the output checks. The table lists standard → retain-static values. The speed denominator is the number of adjacent, within-track steps over the 56-frame field.

| Well | Median objects/frame | Eligible steps | Median step speed, µm/min | Reverse-supported steps |
|---|---:|---:|---:|---:|
| E5, PDL | 1.0 → 25.5 | 19 → 1,345 | 0.063 → 0.623 | 19 → 1,323 |
| A6, coculture | 6.0 → 7.0 | 267 → 311 | 2.618 → 2.384 | 255 → 295 |
| E1, uncoated | 27.0 → 27.0 | 1,324 → 1,331 | 3.363 → 3.392 | 1,217 → 1,223 |

In E5 the standard graph agreed in both directions on every eligible step, while most structures visible in the raw images had no corresponding detection. The changing sample of visible objects helps explain the large speed difference between preprocessing settings. E1 changed little in this field. A6 had an intermediate response and still contained visually ambiguous clusters. Giving each tracklet one vote changes the retain-static speed medians from 0.623 to 0.689 µm/min in E5, 2.384 to 2.139 in A6 and 3.392 to 3.851 in E1. This exposes sensitivity to tracklet duration. Fragmented identities can still contribute multiple tracklets. These are processing comparisons on three fields. [Verified measurements, support counts and QC denominators](matched_fields.csv)

![Raw frames, accepted outlines and incoming steps for the matched E5, A6 and E1 fields](field_links.jpg)

At source frame 172 the E5 standard frame has zero accepted objects. The retain-static frame has 25, with 24 supported incoming steps. Cyan marks an accepted boundary, green an incoming step that meets both the weight and reverse-agreement rules, and orange another measured step. Each scale bar is 25 µm. The full-window medians and support counts above use all frames.

For these small fields Cellpose runs in float32 on a Titan RTX and HOCT uses the CPU solver environment. The CUDA environment's HOCT executable segfaulted during interpreter shutdown after writing a readable graph. The reported matched results use successful native HOCT exits in the independently tested CPU environment. The ordinary stage entry points and the acquisition-frame offsets are recorded in [run_fields.py](run_fields.py).

```bash
CUDA_VISIBLE_DEVICES=0 python docs/tracking-audit/three-well-rerun/run_fields.py /path/to/stacks outputs/three-well-fields \
  --segment-python /path/to/cuda-env/bin/python --link-device cpu
python docs/tracking-audit/three-well-rerun/plot_fields.py outputs/three-well-fields field_links.jpg
```

The standard C5 and D5 fields in the wider plate study each had 56 recorded mask frames and zero retained objects. HOCT now completes in both directions and writes empty numeric track and lineage Parquets, an empty GEFF and a `no_detections` summary. A single occupied frame keeps its detections as isolated nodes. Empty spans have no edges. There is no denominator for link agreement or speed. The matched-field runner returns the observed zero counts and leaves motion estimates missing before reaching the state/validation stages.

## Where did the missing coculture outlines go?

We inspected the three locations identified during visual review. The boxes were selected because of visible discrepancies, so their frequencies cannot estimate a rate of missed cells. At frame 144 the lower-right A6 structure returned no mask pixels with the standard or retain-static settings. Increasing the input width to 1024 px or disabling the flow-consistency filter also gave zero. All cell scores in that box lay below the standard cutoff of zero. An exploratory score cutoff of −2 in the 512 px field still yielded no outline.

The bottom B6 box behaved differently. Standard Cellpose proposals occupied 2,414 pixels, and cleanup removed them. The retain-static setting kept a 1,936-pixel label. In the upper-left B6 box, a single outline included a halo around part of the group. The 1024 px input yielded no proposal at that location. Mask proposals, accepted pixels and cell scores are recorded separately. Cell identities and the correct number of objects within each group remain unknown. [Diagnostic CSV](coculture_cluster_check.csv) · [Matched raw images and contours](coculture_cluster_check.jpg)

## Complete wells on Wahab

The full runs use all 576 frames at 3072 × 3072 px and identical retain-static settings across the three wells. GPU tasks are constrained to V100 nodes to keep Cellpose precision consistent. Full forward and reverse HOCT use the 24-frame chunk setting. The validation crop is 512 px for the expensive relinking checks. Reverse agreement, states, motility and the measurement tables use the full tracking field. The summarized occupancy uses the archived 48-well cutoffs so its definition is comparable across cohorts.

| Slurm array | Work | Resources per well |
|---|---|---|
| 8208699 | Ingest and background correction | 6 CPU cores, 14 GB, 50 min limit |
| 8208700 | Segment, measure objects, link forward and reverse | 1 V100, 8 CPU cores, 76 GB, 18 h limit |
| 8208701 | Validate, compute endpoints, export QC and reports | 12 CPU cores, 84 GB, 8 h limit |

Array indices 0, 1 and 2 denote E5, A6 and E1. Each task depends on the corresponding well in the preceding array. Full results are generated in the cluster scratch space. All three source digests matched after transfer. Ingestion of all 576 frames completed successfully in each well. The stored automatic artifact candidate map covers 18.60% of the E5 field, 6.54% of A6 and 0% of E1. These percentages describe the mask generated before the exclusion switch is applied. [Full-field ingest measurements](full_ingest.csv) An independent compute-node preflight (8209052) loaded Cellpose-SAM and ran HOCT on 61 detections, returning 53 edges with exit code zero.

Each completed well was retrieved and verified before it entered a comparison: full-frame coverage, table lengths, the validation outputs and all five measurement windows. `full_well_report.md`, `full_well_comparison.csv` and `full_well_proximity.csv` in this directory hold the verified results.

[Configuration preparation](prepare_full.py) · [Slurm submission](submit_full.sh) · [Per-stage commands](full_well.sbatch) · [Whole-well measurements](summarize_full.py)


## Six-hour linkage comparisons

The published table uses one row per well and acquisition window. The `start` frame is inclusive and `stop` is exclusive. To recover the fraction of uninterrupted forward edges reproduced by the window solve, sum both `forward_*_shared` counts and divide by that sum plus the two `forward_*_full_only` counts. Window-only edges are tabulated separately. The cut-block miss fraction uses full-only divided by shared plus full-only within those blocks. The first and last 24-frame keep blocks adjoining internal cuts contribute to this category. An interior six-hour window has two such blocks. Each row records settings, flattened-image and label-image agreement and the segmentation source. [One row per well and window](window_link_comparison.csv)

The first four controls cover A6, E1 and E5 at 18–24 h and E1 at 6–12 h. The E1 interior window was segmented on the workstation TITAN RTX and the full movie on a Wahab V100. All 144 input and label frames match. Its independent solve recovers 149,090 of 149,708 uninterrupted within-window forward edges (99.59%). The window contains 644 additional forward edges. Median supported step speed is 3.38464 µm/min in the independent window and 3.38592 µm/min in the cropped full run. Host and solver execution can also contribute to edge differences.

The A6 6–12 h return adds a fifth comparison. All 144 flattened inputs and label images match. The independent window recovered 63,774 of 63,888 forward edges (99.82%). The full graph contributed 114 unique edges and the window graph 124, all in the cut-adjacent blocks. The 42,665 forward edges in the other blocks matched exactly.


The E5 6–12 h comparison completes the six pairs across these two windows. All 144 flattened images and label images match. Of 154,210 within-window forward edges in the uninterrupted run, 154,103 recur in the independent solve (99.93%). The 107 full-only edges include 89 in cut-adjacent blocks and 18 elsewhere. The window has 130 additional forward edges.
