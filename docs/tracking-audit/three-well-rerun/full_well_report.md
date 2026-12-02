# Complete three-well rerun

All three 576-frame, 3072 × 3072 px results passed the collection checks. The table uses the same 6–12 h window in each well. Each baseline speed comes from the archived report. Revised speeds use adjacent within-track steps after retain-static preprocessing.

| Well | Objects/frame, archived → revised | Speed in µm/min, archived → revised | Supported / eligible revised steps |
|---|---:|---:|---:|
| well_E5 | 245.6 → 1082.4 | 0.86 → 0.80 | 146,302 / 149,325 |
| well_A6 | 301.0 → 455.6 | 1.75 → 1.02 | 56,947 / 59,173 |
| well_E1 | 1053.7 → 1054.0 | 3.67 → 3.58 | 131,220 / 142,833 |

Both segmentation and the definition of an eligible step changed relative to the archive. The comparison measures sensitivity to processing. Each condition contributes one well. Proximity episodes have a geometric definition. Independent target identity and fate labels are still needed.

[All windows](full_well_comparison.csv) · [Proximity denominators](full_well_proximity.csv)
