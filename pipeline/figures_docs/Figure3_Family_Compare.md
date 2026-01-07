Figure 3: Family/Module Comparisons

Assembly
- Assembled by: pipeline/16_build_figures.py
- Output: pipeline/out/figures/Figure3_Family_compare.(png|svg|pdf)

Panel A: Pathogenicity class composition (100% stacked)
- Image: pipeline/out/family_class_stacked.png
- Script: pipeline/15_family_deep_compare.py
- X-axis: Gene (MED12, MED12L, MED13, MED13L, CDK8, CDK19, CCNC)
- Y-axis: Proportion (0..1) of AlphaMissense classes
- Classes: likely_benign, ambiguous, likely_pathogenic
- Data sources and locations: AlphaMissense TSVs under pipeline/data/alphamissense/*.tsv (UniProt accessions per family.yaml)

Panel B: Score distributions (violin)
- Image: pipeline/out/family_violin.(png|svg|pdf)
- Script: pipeline/10_family_compare.py
- X-axis: Gene
- Y-axis: AlphaMissense pathogenicity score (0..1)
- Computation: seaborn.violinplot with inner='quartile', cut=0; each point is a substitution score
- Data sources and locations: pipeline/data/alphamissense/*.tsv

Panel C: Normalized high-risk profile overlay
- Image: pipeline/out/family_perpos_frac0.9_overlay.png
- Script: pipeline/15_family_deep_compare.py
- X-axis: Normalized position (0..1), computed as residue/L where L is UniProt sequence length
- Y-axis: Fraction >= 0.9 (window-smoothed, w=21)
- Computation: per-position fraction >=0.9, then centered rolling mean (w=21); D100 mapped line drawn for each protein using Needleman–Wunsch mapping (where available)
- Data sources and locations: pipeline/data/alphamissense/*.tsv, UniProt JSON metadata pipeline/out/uniprot_*.json

Panel D: Aligned D100±20 heatmap
- Image: pipeline/out/family_aligned_D100_heatmap.(png|svg|pdf)
- Script: pipeline/12_family_align_map.py
- X-axis: Positions 80..120 in MED12 (reference)
- Y-axis: Proteins (rows: MED12, MED12L, MED13, MED13L)
- Color: AlphaMissense mean per mapped position (0..1)
- Computation: MED12 vs target sequences aligned by Needleman–Wunsch; MED12 positions mapped to target positions; window values looked up from target per-position mean
- Data sources and locations: UniProt sequences pipeline/out/uniprot_Q93074.json (MED12) and target accessions; AlphaMissense TSVs under pipeline/data/alphamissense/{ACC}.tsv

Notes
- family.yaml defines gene→UniProt→TSV path mapping used by scripts
- Mapping precision around indels/gaps can affect local heatmap cells (NaN where unmapped)

Conclusions
- Module members share a similar high-risk contour in regions corresponding to MED12’s N-terminus.
- Class composition and score distributions suggest MED12 is relatively enriched for high-risk positions among peers.
