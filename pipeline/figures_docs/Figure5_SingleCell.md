Figure 5: Single-cell Expression (HPA)

Assembly
- Assembled by: pipeline/16_build_figures.py
- Output: pipeline/out/figures/Figure5_SingleCell.(png|svg|pdf)

Panel A: Brain-related cell types (MED12)
- Image: pipeline/out/hpa_med12_sc_brain_bar.(png|svg|pdf)
- Script: pipeline/18_hpa_brain_focus.py
- X-axis: Brain-related cell types (subset heuristic on name)
- Y-axis: nTPM (HPA RNA single cell type)
- Computation: Filter HPA long table to brain-related; sort by nTPM; top N=25
- Data sources and locations: pipeline/out/hpa_single_cell_MED12.tsv from pipeline/17_parse_hpa_single_cell.py; source zip at pipeline/data/scrna/hpa_single_cell_type.tsv.zip

Panel B: Major cell-type groups (median)
- Image: pipeline/out/hpa_med12_sc_major_groups.(png|svg|pdf)
- Script: pipeline/18_hpa_brain_focus.py
- X-axis: Heuristic major groups (Excitatory, Inhibitory, Astrocyte, Oligodendrocyte, OPC, Microglia/Macrophage, Endothelial, Pericyte, Ependymal, Schwann)
- Y-axis: Median nTPM per group
- Computation: Map cell_type→group; group-by median
- Data sources and locations: same as Panel A

Panel C: Family heatmap across brain-related cell types
- Image: pipeline/out/hpa_family_sc_brain_heatmap.(png|svg|pdf)
- Script: pipeline/19_hpa_family_expression.py
- X-axis: Gene (MED12, MED12L, MED13, MED13L, CDK8, CDK19, CCNC)
- Y-axis: Top brain-related cell types (by max expr across genes; default top 20)
- Color: Median nTPM
- Data sources and locations: HPA zip at pipeline/data/scrna/hpa_single_cell_type.tsv.zip; family defined in pipeline/family.yaml

Notes
- HPA dataset: https://www.proteinatlas.org/about/download (RNA single cell type). Local snapshots used.

Conclusions
- MED12 is broadly expressed across brain-related cell types, with balanced expression across major groups.
- Family-level heatmap supports accessibility of the Mediator module across neural and glial lineages.
