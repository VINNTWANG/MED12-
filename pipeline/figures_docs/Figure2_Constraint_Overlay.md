Figure 2: Constraint Overlay (AM + MTR + CCR)

Assembly
- Assembled by: pipeline/16_build_figures.py
- Output: pipeline/out/figures/Figure2_Constraint_Overlay.(png|svg|pdf)

Underlying composite images
- Full length overlay: pipeline/out/overlay_am_ccr_mtr.(png|svg|pdf)
- D100 zoom: pipeline/out/overlay_am_ccr_mtr_zoom.(png|svg|pdf)
- Script: pipeline/26_overlay_am_ccr_mtr.py

Panel A: Full-length overlay (3 stacked axes)
- Top axis
  - X-axis: Residue position (1-based)
  - Left Y: AlphaMissense mean (window-smoothed, w=21)
  - Right Y: Fraction >= 0.9 (window-smoothed, w=21)
  - D100: vertical dashed red line at position 100
- Middle axis
  - Y: CCR per-residue score (percentile or mapped value; offline mapping)
- Bottom axis
  - Y: MTR per-residue score (lower = more constrained)

Panel B: Zoom around D100
- Same three tracks as Panel A, restricted to positions 60–140
- Highlights the band-like elevation instead of a sharp spike

Parameters and computation
- AM sliding-window profiles: input pipeline/out/sliding_window_profiles_w21.csv (from pipeline/08_sliding_window_profiles.py)
- CCR mapping: pipeline/22c_ccr_offline_map.py
  - Inputs: pipeline/data/constraint/gencode.v19.annotation.gtf.gz, pipeline/data/constraint/ccr.bed(.gz)
  - Output: pipeline/out/ccr_by_residue.(tsv|png|svg|pdf)
- MTR per-residue: pipeline/24b_mtr_from_gene_csv.py
  - Input: pipeline/data/constraint/mtr_MED12.csv
  - Output: pipeline/out/mtr_by_residue.(tsv|png|svg|pdf)

Data sources and locations
- AlphaMissense: AlphaMissense-Search-Q93074.tsv (root)
- CCR BED: pipeline/data/constraint/ccr.bed.gz (local snapshot)
- Gencode GTF: pipeline/data/constraint/gencode.v19.annotation.gtf.gz (local snapshot)
- MTR per-gene CSV: pipeline/data/constraint/mtr_MED12.csv (local snapshot)

Notes
- Tracks are correlated (not independent). Use as contextual background.

Conclusions
- AlphaMissense, MTR and CCR jointly indicate heightened sensitivity across the MED12 N-terminus.
- The D100 region fits a broader sensitive band, not a sharp single-residue hotspot.
