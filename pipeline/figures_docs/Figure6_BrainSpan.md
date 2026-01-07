Figure 6: BrainSpan (Developmental/Region)

Assembly
- Assembled by: pipeline/16_build_figures.py
- Output: pipeline/out/figures/Figure6_BrainSpan.(png|svg|pdf)

Underlying images and scripts
- Top structures: pipeline/out/brainspan_MED12_top_structures.(png|svg|pdf)
- Developmental curve: pipeline/out/brainspan_MED12_dev_curve.(png|svg|pdf)
- Region x age heatmap: pipeline/out/brainspan_MED12_region_age_heatmap.(png|svg|pdf)
- Script: pipeline/23b_brainspan_aggregate.py

Panel A: Top brain structures (median)
- X-axis: Expression (unit: as provided by BrainSpan gene matrix; numeric)
- Y-axis: Brain structures (median across samples), top 20
- Computation: Aggregate sample-level expression to median by structure

Panel B: Developmental trajectory
- X-axis: Age (weeks, approximate). Parsing of labels (pcw/yrs/mo) to weeks via heuristic parser
- Y-axis: Expression (numeric)
- Visuals: Points (all samples), binned median curve (20 bins)

Panel C: Structures x age bins heatmap
- X-axis: Age bins (quantiles of weeks)
- Y-axis: Top brain structures (by median)
- Color: Median expression per (structure, age bin)

Data sources and locations
- Matrix ZIP: pipeline/data/brainspan/genes_matrix_csv.zip (local snapshot)
- Rows metadata: pipeline/data/brainspan/rows_metadata.csv or inside ZIP
- Columns metadata: pipeline/data/brainspan/columns_metadata.csv or inside ZIP

Notes
- Column alignment heuristics are applied to match samples; ensure metadata versions match the matrix.

Conclusions
- MED12 shows consistent expression across multiple brain structures and developmental stages.
- Spatiotemporal patterns align with HPA single-cell results, supporting biological accessibility in cortex-related contexts.
