Figure 1: MED12 AlphaMissense Overview

Assembly
- Assembled by: pipeline/16_build_figures.py
- Output: pipeline/out/figures/Figure1_MED12_overview.(png|svg|pdf)

Panel A: Sliding-window profiles
- Image: pipeline/out/sliding_window_profiles.(png|svg|pdf)
- Script: pipeline/08_sliding_window_profiles.py
- X-axis: Amino acid position (1-based, residues of MED12)
- Y-axis: Two overlaid series
  - Mean AlphaMissense score (unitless, 0..1)
  - Fraction >= 0.9 (unitless proportion, 0..1), window-smoothed
- Visuals: D100 marked by vertical line; domains shaded from pipeline/out/domains_parsed.tsv
- Parameters and computation
  - Per-position aggregation: mean, max, fraction >= 0.7 and >= 0.9 across all substitutions
  - Sliding window: centered rolling mean with window size k=21 (min_periods=max(3,k//3))
  - Domain parsing: pipeline/04_domains_map.py converts MED12_domains_Klatt2020_complete (1).csv into domains_parsed.tsv
- Data sources and locations
  - AlphaMissense TSV: AlphaMissense-Search-Q93074.tsv (root)
  - Domains CSV: MED12_domains_Klatt2020_complete (1).csv (root)
  - Config and paths: pipeline/config.yaml

Panel B: AlphaFold pLDDT curve
- Image: out/plddt_vs_position.(png|svg|pdf)
- Script: pipeline/03_structure_plddt.py
- X-axis: Residue position (1-based)
- Y-axis: pLDDT (0..100)
- Parameters and computation
  - pLDDT parsed from B-factor column of ATOM records, averaged per residue
  - D100 annotated (scatter and label)
- Data sources and locations
  - AlphaFold PDB: AF-Q93074-2-F1-model_v6.pdb (root)

Panel C: Distance-to-D100 trend
- Image: pipeline/out/score_vs_distance_from_100.(png|svg|pdf)
- Script: pipeline/09_distance_to_d100.py
- X-axis: Distance to residue 100 (absolute |position-100|, in amino acids)
- Y-axis: Mean AlphaMissense score (unitless)
- Parameters and computation
  - Per-position mean of AlphaMissense scores
  - Spearman correlation between distance and mean score (rho, p-value annotated in title)
  - Red line: moving average by exact distance bins
- Data sources and locations
  - AlphaMissense TSV: AlphaMissense-Search-Q93074.tsv (root)

Panel D: D100 substitution spectrum
- Image: pipeline/out/d100_substitutions_bar.png
- Script: pipeline/02_d100_focus.py
- X-axis: Substitution label at D100 (e.g., D100I)
- Y-axis: AlphaMissense pathogenicity score (unitless, 0..1)
- Parameters and computation
  - All substitutions at position 100 ranked by score; D100I highlighted (red)
  - Summary JSON: pipeline/out/d100_focus_summary.json (top3, D100I score/class)
- Data sources and locations
  - AlphaMissense TSV: AlphaMissense-Search-Q93074.tsv (root)

Notes
- Font and style: Arial via pipeline/utils_config.py and matplotlibrc
- Configurable key positions (e.g., 100) set in pipeline/config.yaml

Conclusions
- MED12 N-terminus shows a band-like elevation in AlphaMissense risk; D100I ranks highly among substitutions.
- pLDDT context suggests a plausible flexible/interface region rather than a disordered tail.
