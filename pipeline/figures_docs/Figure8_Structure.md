Figure 8: Structure (3D)

Assembly
- Assembled by: pipeline/16_build_figures.py
- Output: pipeline/out/figures/Figure8_Structure.(png|svg|pdf)

Underlying images and script
- Overview (Cα + pLDDT): pipeline/out/structure_calpha_plddt.(png|svg|pdf)
- Front view (aligned to D100): pipeline/out/structure_calpha_plddt_front.(png|svg|pdf)
- D100 local neighborhood (≤10 Å, Cα): pipeline/out/structure_neighbors_d100.(png|svg|pdf)
- Script: pipeline/33_structure_annotate.py
  - Enhanced panels generated with: pipeline/33b_structure_annotate_enhanced.py

Panel A: Cα + pLDDT overview
- Axes: 3D coordinates (Å) from AlphaFold model
- Color: pLDDT (0..100) mapped to viridis colormap
- Annotations: CDK8-binding region (30–41) in orange; D100 as large red sphere with text

Panel B: Front view aligned to D100
- Method: Rotate coordinates so centroid→D100 vector aligns to +Z (Rodrigues' formula), then view_init(elev=0, azim=-90)
- Purpose: Improve visibility of D100 position

Panel C: Zoomed local path (80–120)
- Axes: 3D coordinates (Å)
- Path: Residues 80–120 polyline highlighted; D100 emphasized

Data sources and locations
- AlphaFold PDB: AF-Q93074-2-F1-model_v6.pdb (root)
- pLDDT: Parsed from B-factor of ATOM records

Notes
- Structural views are illustrative; no binding energy or docking scores are inferred.

Conclusions
- D100 is spatially highlighted within the AlphaFold model; pLDDT coloring and domain annotation provide interpretive context.
- Structural panels support localization and communication, not mechanistic proof of interaction disruption.

Supplementary Panels
- D100 local neighborhood at multiple radii (Cα distance):
  - ≤8 Å: pipeline/out/structure_neighbors_d100_r8.(png|svg|pdf)
  - ≤10 Å: pipeline/out/structure_neighbors_d100_r10.(png|svg|pdf)
  - ≤12 Å: pipeline/out/structure_neighbors_d100_r12.(png|svg|pdf)
- Rendering details:
  - Neighbors are colored by distance gradient (closer → darker; YlOrRd colormap).
  - Up to 5 closest neighbor residues (excluding D100) are labeled by index to aid discussion.
  - Uses Cα–Cα distances as an approximate spatial neighborhood; does not imply side‑chain contacts or binding energetics.
