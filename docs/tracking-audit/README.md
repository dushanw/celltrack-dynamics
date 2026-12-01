# Reading movement from the Jurkat plate

The clearest comparison on this plate is movement on Cell-Tak or Retronectin versus uncoated wells at the same seeding density. At 6–12 h, both an image-only measurement and archived linked speeds put each coating below its uncoated control in all six matched plate rows. Individual cell trajectories are a harder endpoint. In the late A1 crop, only 672 of 1,019 measured one-frame steps met the revised weight and reverse-agreement criteria.

This audit uses the 48 reconstructed 8-bit TIFFs, the lab plate map, the archived whole-well tracking tables, and new HOCT runs on two A1 crops. The movies have 576 frames at 2.5 min intervals and 0.5 µm/px. These measurements share one plate. Ground-truth identities, cell types and viability labels are unavailable. The two revised A1 movies can also be explored in the [viewer bundle](A1-viewer.zip).

A follow-up compares standard and retain-static preprocessing on the same E5, A6 and E1 fields and tracks the three complete-well reruns on Wahab. The coculture diagnostic traces the visually flagged structures through the Cellpose score, returned masks and cleanup. [Three-well follow-up](three-well-rerun/README.md)

A nine-condition semi-synthetic benchmark adds known identity correspondences for rendered movies. Across the nine paired comparisons the revised linker increased the supported fraction by 1.36–2.88 percentage points, while supported-link precision changed by −0.28 to +0.04 percentage points. In the densest, fastest case, 56.7% of supported links recovered the true identity under the specified matching tolerance. These numbers are specific to the rendering and match tolerance. The real-well step length and spacing come from imperfect tracks and detections. Relating those quantities to the simulated grid is a descriptive lookup and does not establish bounds on real-well accuracy. [Benchmark methods](../benchmark/README.md) · [Results by condition](../benchmark/benchmark_summary.csv)

## Which endpoint answers which question?

| Question | Measurement and denominator | What changes the interpretation |
|---|---|---|
| How much does this well move? | Median image turnover over sampled adjacent pairs in a fixed window. Compare one number per well, showing both replicates. | Crowding, changing focus, motion of the whole field, large stationary structures and halo size affect the score. Large movements saturate. |
| How fast are detected cells moving? | Median magnitude of adjacent, within-track steps in µm/min. Also report the fraction with a matching reverse edge and their median speed. | Long-lived and easy-to-link cells have greater representation. A lower median among supported steps shows selection for easier links. |
| How far did one cell travel? | Sum centroid-to-centroid segment lengths for its observed tracklet. Report duration, number of gap links, and path from adjacent frames alongside it. | A gap contributes a straight chord. Sampling misses turns between frames. A wrong identity can increase or decrease path length. A fragment covers only part of a cell's lifetime. |
| What was its velocity? | Signed x and y displacement divided by elapsed time. Per-frame and tracklet tables also report scalar speed. Image y increases downwards. | Vectors from cells moving in opposite directions can cancel. Mean velocity and mean speed answer different questions. |
| How do states or contacts change? | Use common speed thresholds for plate comparisons. Inspect counts, assessed edges and lag support. Score proximity and duration against reviewer-identified targets. | A missed frame can hide an entire contact. Type, directed pursuit and target death need separate evidence. |

## Three main results

**1. Raw images give a bulk cross-check across all 48 wells.** At 6–12 h the rank correlation between image turnover and the archived whole-well median linked speed was 0.889 (48 wells), or 0.855 using the 38 wells in the archived A/B quality tiers. The correlation fell to 0.754 at 18–24 h. The same 6–12 h ranking had correlations of 0.994 and 0.996 when the image threshold changed from 10 intensity levels to 6 or 15. These are descriptive checks on one acquisition. [Well and window results](well_activity.csv) · [Rank checks](rank_checks.csv)

| 10,000 seeded per well | Wells | Turnover, 6–12 h | Archived linked speed, µm/min |
|---|---|---|---|
| Uncoated | E1 / F1 | 0.569 / 0.560 | 3.67 / 3.82 |
| Cell-Tak | E2 / F2 | 0.261 / 0.253 | 0.97 / 1.12 |
| Rapamycin | A1 / B1 | 0.777 / 0.788 | 7.99 / 8.61 |
| Tumour coculture | A6 / B6 | 0.243 / 0.247 | 1.75 / 1.83 |

The A1/B1 ranking supports rapid image change. Both wells had tier C tracking in the archived analysis, which limits absolute speed and distance estimates. H2 (Cell-Tak) scored 0.414 versus 0.292 in G2, its same-density replicate. G4/H4 (Retronectin) scored 0.408/0.268. These are specific fields to review for focus, morphology and local coverage before explaining a replicate difference biologically. At 5k/10k on PDL, visible structures were routinely excluded from tracking. [Matched coating effects](matched_wells.csv) · [Archived quality reasons](../plate-analysis/well_qc_tiers.csv)

**2. A chunk boundary could remove a reverse link even for an isolated cell.** We reran the original and revised HOCT code on identical released images and masks. Each run used a central 384 × 384 px field and 56 frames. The old reverse pass lacked the preceding image for its first retained target in each new chunk. The revised solver sees images on both sides of each retained interval. The comparison below uses the same *physical frames* in both versions, the two original chunk joins at local frames 26 and 52. [Counts at both versions’ joins](a1_stitching.csv)

| A1 crop | Forward edges at those frames, old / new | Matching reverse edges, old / new | Agreement over all forward edges, old / new |
|---|---:|---:|---:|
| Early, movie frames 0–55 | 29 / 29 | 0 / 23 | 691/840 (82.3%) / 707/841 (84.1%) |
| Late, movie frames 480–535 | 48 / 48 | 0 / 31 | 656/1,211 (54.2%) / 704/1,214 (58.0%) |

![Three consecutive raw images each for a sparse and dense A1 correspondence](link_review.jpg)

In the upper sequence both runs on the revised partition select the same isolated object, 4.9 px from its previous centroid. In the lower sequence a cluster rearranges. Forward and reverse tracking assign different parents to the same bright target at frame 506. The two candidate displacements are 27.0 and 12.4 px. The third frame supplies context, but the identities remain ambiguous by eye. Teal marks the forward assignment, orange the alternative reverse assignment, and each scale bar is 10 µm. These examples illustrate the mechanism and cannot estimate a population error rate. [Crop coordinates and node IDs](link_review.csv)

**3. Automatic artifact exclusion can remove visible cells.** We reran Cellpose-SAM on fixed central 512 × 512 px fields at frame 144. The automatic artifact map covered 28.5% of the E5 PDL crop and 0% of its matched E1 uncoated crop. With the same model predictions and the standard background, switching off only the exclusion changed E5 from 1 to 24 objects and E1 from 32 to 32. Several of the recovered outlines coincide with structures visible in the raw E5 field. In A6 the count changed from 5 to 6 and in B6 from 10 to 12. Lifting the 6,000 px² upper area cap gave the same counts in every tested setting. The largest raw predictions in A6 and B6 at standard smoothing covered 1,666 and 2,644 px². In these fields the remaining missed outlines require examination of the segmentation inputs and proposals. Cell type remains unverified. [Full two-factor sensitivity table](segmentation_check.csv)

![Raw images and Cellpose contours in the A6, B6, E5 and E1 fields](segmentation_check.jpg)

The right column combines a broader illumination estimate (64 px Gaussian smoothing of the temporal median) with automatic exclusion switched off. The CSV varies the two settings separately. The comparison uses one frame per well and estimates artifacts from a 1,024 px field surrounding the evaluated centre. More detections can include debris, optical structures or newly split objects. For an affected well, the two configuration values `ingest.background_sigma_px` and `segmentation.apply_bubble_mask` allow a controlled rerun in a separate output directory. The Wahab config generator also accepts `--retain-static` for this two-setting comparison. It writes a separate config and output tree for the chosen well, so the original masks and cached links remain available. The per-well Slurm script accepts the same selection through `RETAIN_STATIC=1`. The four-field check supports a targeted sensitivity run. It leaves the choice of production mask settings open pending review of more sites.

## What the numbers measure

**Image turnover.** Average each 2 × 2 pixel block of raw phase. Take the absolute difference between Gaussian-smoothed images at scales of 1 and 6 binned pixels. Mark pixels whose contrast exceeds 10 levels on the 8-bit scale. For adjacent foreground maps with coverage fractions *p* and *q*, divide the changed pixel fraction by *p(1−q) + q(1−p)*. A repeated image gives zero. Independent spatial occupancies have expectation near one, and the index can exceed one. A blank or saturated mask yields a missing value. The calculation weights structures by visible footprint. The study samples one adjacent pair every 12 frames, giving 48 pairs per well and 12 per six-hour window. [All 2,304 image pairs at three thresholds](activity_pairs.csv)

Equal numbers are plausible only over a tested motion and density range. In 12 synthetic fields per cell count, a uniform four-pixel step gave mean scores 0.467 with 10 cells and 0.455 with 1,000. At twelve pixels the scores were 1.001 and 0.783. At 36 px both were already approximately one. In real repeated stills the score was zero in all six controls. Shifting the E2 still by two pixels produced 0.133 compared with 0.254 for its actual next frame. A tracker-free measure can therefore flag change even when the microscope moves. [Known-motion density controls](synthetic_density.csv) · [Real-image nuisance controls](image_controls.csv)

**Distances, velocities and evidence.** The revised state table records time between observations, step speed and signed velocity components. Plate speeds, pooled thresholds and occupancy use adjacent within-track steps, with an explicit coverage column. The reverse flag joins on *both* endpoints after lineage repair. An untested edge cannot qualify for the reverse-supported subset. Exact-lag transitions skip targets that fall inside a missing interval. Dwell times stop at gaps, and MSD/VACF use contiguous runs on either side. For HOCT an edge weight of one is often a placeholder. Forward/reverse agreement measures algorithmic consistency.

In the early crop, the revised median adjacent speed was 3.49 µm/min over 774 steps, and 3.07 over the 677 supported steps. In the late crop the corresponding values were 6.62 over 1,019 and 5.78 over 672. Tracklet 2 in the early crop covered 46.97 µm over 27.5 min, or 1.71 µm/min. Its mean velocity vector was (−0.697, +0.145) µm/min. All 11 steps were present and agreed in reverse. These are reconstructed examples with local track IDs. [Support and gap counts](a1_measurements.csv) · [All 147 tracklets](a1_tracklets.csv) · [Velocity over time](a1_velocity_by_frame.csv)

**Coculture and uncertainty.** A6/B6 contain 5k CAR-negative Jurkat plus 5k tumour cells. E1/F1 match total seeding and C1/D1 match Jurkat seeding. In the archived mixture, speed helped assign a tumour-like label. The same model assigned that label to 10.9% of tracks in Jurkat-only controls. [Archived coculture analysis](../plate-analysis/findings_coculture.md)

We therefore ran a size-only proximity screen on all 96 frames of each published 6–10 h, 640 px excerpt in A6, B6, E1 and F1. A tracklet needs three interior mask observations to assign its median area. Small means ≤200 µm² and large means ≥300 µm². A candidate episode requires the same two tracklets, a distance ≤2 µm between their nearest mask pixels, and at least two consecutive frames. The denominator is small tracklets with at least one pair of consecutive interior observations. Border-cut masks and ambiguous overlay colours were excluded. These rules create a shortlist for reviewing raw footage. The coculture viewer places its crop in a more populated region, while E1/F1 use the centre. Frequencies describe the excerpts.

| Excerpt | Small tracklets with repeated proximity / eligible | With the large-object cutoff raised to 400 µm² |
|---|---:|---:|
| A6 | 6 / 35 | 2 / 35 |
| B6 | 19 / 52 | 4 / 52 |
| E1, Jurkat only | 0 / 59 | 0 / 59 |
| F1, Jurkat only | 1 / 24 | 0 / 24 |

The F1 event illustrates how two Jurkat-like structures can satisfy the same geometric rule. The large drop at the stricter cutoff shows why assigning tumour identity by size is fragile. The first repeated episode by time in each positive excerpt is shown below. Teal outlines mark the smaller tracklet, orange the larger. Scale bars are 10 µm. The review table gives original movie frames, track IDs, and whether either tracklet was unobservable immediately before or after the episode. The shown A6/B6 pairs are already adjacent when the excerpt starts. [Screen denominators and exclusions](coculture_screen.csv) · [Episode review list](coculture_episodes.csv)

![Raw consecutive frames and the two segmented objects in A6, B6 and the F1 control](proximity_review.jpg)

For a biological contact endpoint, label candidate targets independently of speed and size, distinguish ongoing contact from new approach, and adjudicate target fate. A target leaving focus, merging or disappearing has unresolved fate. Estimating a killing fraction requires identified targets, contact histories and viability or independently adjudicated death. The current screen measures geometrical proximity.

**Fourier cross-check.** The companion analysis fits image correlations over wavelength and time lag. In the one-step random-walk simulations its inferred MSD was 1.01–1.05 times the known signal-weighted value. With clustered starts, an immobile fraction and heterogeneous speeds, this ratio reached 15.46. Use correlation decay as an exploratory image feature. Per-cell speed distributions, immobile fractions and long-lag displacement inferred from this fit are strongly model-dependent. [Simulation results](../benchmark/trackfree_simulation.csv) · [Fourier estimates by well](../benchmark/trackfree_metrics.csv)

**Between-condition inference.** Use a well as the experimental unit. Show the difference to the same-row uncoated control within each seeding density, the two replicate values and QC. The median matched-row turnover differences across rows C–H were −0.300 for Cell-Tak and −0.241 for Retronectin. Lineage or time-block resampling describes within-well sampling variability. It cannot supply independent treatment replicates. If allocation and replication justify exchangeability, permute condition labels among wells within design blocks. With only two wells per arm at a density, an unrestricted two-sided exact two-group comparison has only six assignments and a smallest attainable p-value of 2/6. Additional independent plates and blinded sparse/dense annotations would support stronger claims about conditions and ID accuracy.

## Reproducing the audit

From the repository root, install the project with `python -m pip install -e ".[test]"` in a compatible Python environment. The paired runs used HOCT 0.3.0 on CPU. The segmentation check used Cellpose 4.2.1.1 with its cpsam_v2 weights in float32. The image turnover CLI uses NumPy, SciPy, pandas and tifffile. For new frame rates, supply the acquisition interval explicitly. Changing magnification, bit depth or phase reconstruction requires rechecking the contrast scales.

```bash
python -m celltrack.activity ../well_*_stack.tif --stride 12 --threshold 6 10 15 --jobs 6 \
  --out docs/tracking-audit/activity_pairs.csv
python docs/tracking-audit/summarize.py
python docs/tracking-audit/density_controls.py ..
python docs/tracking-audit/segmentation_check.py ..
python docs/tracking-audit/coculture_screen.py outputs/review/proximity-inputs --movies ..
bash docs/tracking-audit/run_excerpts.sh ..
python -m pytest -q tests
```

The excerpt script checks the two released archive digests and uses upstream commit `28732ba` for the old solver. The shared masks isolate the linker change. The segmentation experiment uses the original TIFFs and independent Cellpose inference. The archived plate tables remain the reference for the historical whole-well comparison. The new full-plate measurement is the raw-image readout. The revised tracker was exercised on excerpts. A separate 16-frame E1 crop (original frames 144–159, y/x 1408–1663) passed from raw TIFF through ingestion, Cellpose, forward/reverse tracking, validation, states, motility and overlay rendering. Its 130 detections and 118 forward links verify the execution path. [Public A1 input bundles](https://github.com/dushanw/celltrack-dynamics/releases/tag/demo-v1)

To open the bundled local viewer, extract `A1-viewer.zip` into its own directory and run `python -m http.server 8000 --bind 127.0.0.1` there. Open `http://127.0.0.1:8000/`, select an excerpt, and scrub the frames with masks, trails and reverse agreement visible.
