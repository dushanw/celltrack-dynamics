# How the simulation evidence was constructed

The figures use the stored benchmark TIFFs, truth IDs and pipeline outputs. E1 supplies both the real cell appearances and the comparison images. This comparison assesses resemblance within that source well. Identity accuracy is measurable in the simulated movies because the renderer records an ID for each pasted object. The real trajectories used here are tracking estimates.

## Images and densities

The construction panel reproduces four of the actual 400 donor patches. The source thumbnails are 64 × 64 px. The simulator adds each rotated, background-subtracted donor to the temporal-median E1 background. It assigns persistent IDs, moves objects with a heterogeneous, weakly persistent random walk and soft repulsion, adds noise and occasionally changes the donor appearance. The 48-frame median background samples the 576-frame source across the full experiment. An exact replay of `n120_s22`, seed 120022, matched every stored movie pixel and every truth-table row. It models trajectories, appearances and crowding; division, death and tumour identity are outside the generator. [Simulator](../../celltrack/synth.py) · [Construction figure](../benchmark/figures/sim_construction.png)

We compared equal 896 × 896 px fields over 48 frames in the three nominal density regimes. The synthetic reference for matching was the middle nominal speed, 22 px/frame. We searched a fixed 3 × 3 grid of E1 fields (origins 0, 1088 and 2176 px on each axis) and all contiguous 48-frame windows. Selection minimized the difference in mean **detected** objects per frame. The selection used counts alone. Within each chosen window, the image is the earliest frame whose count is closest to its own window mean. All images use the same stored 0–255 display range. A 0.5 µm/pixel calibration gives a field width of 448 µm. Each pair of successive frames is 2.5 minutes apart.

| Nominal objects | Real E1 origin (y, x) px | Real acquisition frames, stop exclusive | Real / simulated 48-frame mean | Real / simulated counts in displayed frames |
|---:|---:|---:|---:|---:|
| 40 | 2176, 0 | 61–109 | 37.08 / 37.19 | 37 / 37 |
| 120 | 1088, 0 | 289–337 | 125.69 / 125.69 | 125 / 126 |
| 240 | 0, 2176 | 519–567 | 236.79 / 236.44 | 237 / 236 |

At the middle density, measured median mask area was 277.5 µm² in E1 and 153.5 µm² in the simulation. Median nearest-neighbour spacing was 18.12 versus 19.35 µm; median adjacent step was 7.80 versus 8.97 µm. The known synthetic median step in this comparison was 9.20 µm. The sparse and crowded pairs were selected by the same procedure. Different E1 times and positions contributed to each density. The comparison does not isolate a causal effect of cell density. [Sparse](../benchmark/figures/sim_density_040.png) · [Middle](../benchmark/figures/sim_density_120.png) · [Crowded](../benchmark/figures/sim_density_240.png)

## Charts and identity checks

The histogram table has 54 distributions spanning the nine simulated conditions and three real comparison fields. `density_nominal`, `nominal_step_px`, `series`, `metric` and `bin_index` identify one row. Real rows have an empty nominal-step field. For each series and metric, `fraction` is `count / n_total`. The last bin includes all observations above its lower bound. A chart can use `bin_label` in `bin_index` order against `100 × fraction`. The real and measured simulation rows use the same rules.

- **Cell area** uses fully contained segmentation masks with centroids at least 24 px from the field boundary. It is measured in µm². The additive renderer supplies no true binary instance outlines, so there is no truth-area series.
- **Nearest-neighbour distance** is the Euclidean distance from each interior centroid to its nearest other visible centroid in that frame, in µm. Potential neighbours include the full 896 px field. The denominator is the number of eligible object observations.
- **One-frame step** uses two consecutive observations in the same tracklet, both inside the 24 px guard. The denominator is the number of eligible steps. The real and simulated measured curves use tracked steps; the truth curve uses successive positions of actual simulator IDs. Units are µm per 2.5-minute interval.

The easy/hard image shows every scored forward link with both detected endpoints inside the same central 448 × 448 px crop, from simulation frame 19 to 20. Position matching to truth is one-to-one within 12 px. A circle marks a link consistent with one known ID. A cross marks a different ID or an unmatched endpoint. The sparse, short-step movie gives 13/13 correct in the illustration and 1,717/1,747 (98.3%) over the scored movie. The dense, long-step movie gives 16/40 in the illustration and 4,059/8,638 (47.0%) overall. Both density and nominal motion differ between these examples. [Scored images](../benchmark/figures/sim_links.png) · [Scoring definition](../../celltrack/benchmark/score.py) · [Benchmark table](benchmark_summary.csv)

[Chart bins](../benchmark/sim_histograms.csv) · [Image coordinates, frame numbers and counts](../benchmark/sim_evidence_sources.csv)

Reproduce the figures and verify the middle-density movie against its seed from the repository root.

```bash
python celltrack/benchmark/make_sim_evidence.py --stack ../well_E1_stack.tif \
  --full-e1 outputs/three-well-rerun-7d54c17/full/well_E1 --bench ../work/bench --verify-replay
python celltrack/benchmark/make_endpoint_example.py --well outputs/plate-window/well_A6
```
