"""
Assemble an integrative Markdown report from available outputs.
This is deterministic and offline-friendly.
"""
from pathlib import Path
import json
from utils_config import load_config


def read_json(p: Path):
    if p.exists():
        return json.loads(p.read_text(encoding='utf-8'))
    return None


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base / Path(cfg['out_dir'])).resolve()
    out.mkdir(parents=True, exist_ok=True)

    am_summary = read_json(out / 'med12_overall_summary.json')
    d100_summary = read_json(out / 'd100_focus_summary.json')
    struct_summary = read_json(out / 'structure_summary.json')
    gnomad_constraint = read_json(out / 'gnomad_constraint.json')

    lines = []
    lines.append(f"# MED12 Integrative Analysis (focus on D100I)\n")
    lines.append(f"Gene: {cfg.get('gene')} | UniProt: {cfg.get('uniprot')}\n")

    lines.append("## AlphaMissense Overview\n")
    if am_summary:
        lines.append(f"- Total variants: {am_summary['n_total_variants']} across {am_summary['positions_covered']} positions")
        lines.append(f"- Mean score: {am_summary['mean_score']:.3f}; ≥0.7 fraction: {am_summary['pct_ge_0_7']:.2%}; ≥0.9 fraction: {am_summary['pct_ge_0_9']:.2%}\n")
    else:
        lines.append("- AlphaMissense summary not available.\n")

    lines.append("## D100 Substitution Spectrum\n")
    if d100_summary:
        lines.append(f"- D100 substitutions observed: {d100_summary['n_d100_variants']}")
        if d100_summary['d100i_present']:
            lines.append(f"- D100I: score {d100_summary['d100i_score']:.3f} ({d100_summary['d100i_class']})")
        if d100_summary['top3']:
            top = ", ".join([f"{t['aa_change']}:{t['pathogenicity score']:.3f}" for t in d100_summary['top3']])
            lines.append(f"- Top substitutions: {top}\n")
        lines.append("![D100 substitutions](d100_substitutions_bar.png)\n")
    else:
        lines.append("- D100 summary not available.\n")

    lines.append("## Structure (AlphaFold pLDDT)\n")
    if struct_summary:
        lines.append(f"- Median pLDDT: {struct_summary['median_plddt']:.1f} | pLDDT@100: {struct_summary['plddt_at_100']}\n")
        lines.append("![pLDDT vs position](plddt_vs_position.png)\n")
    else:
        lines.append("- Structure summary not available.\n")

    # Optional external integrations
    lines.append("## Optional External Evidence\n")
    # ClinVar
    clinvar = Path(out / 'clinvar_med12_counts.tsv')
    if clinvar.exists():
        lines.append("- ClinVar variant summary integrated (see clinvar_med12_counts.tsv).\n")
    else:
        lines.append("- ClinVar: pending local TSV.\n")
    # gnomAD
    gnomad = Path(out / 'gnomad_med12_summary.tsv')
    if gnomad.exists():
        lines.append("- gnomAD variant/constraint summary integrated.\n")
    else:
        lines.append("- gnomAD: pending local TSV.\n")
    # STRING/Reactome
    if (out / 'string_med12_neighbors.tsv').exists() or (out / 'string_med12_network.tsv').exists():
        lines.append("- STRING neighbors available (string_med12_*).\n")
    else:
        lines.append("- STRING: pending local TSV.\n")
    if (out / 'reactome_ranked.tsv').exists() or (out / 'reactome_from_string.tsv').exists():
        lines.append("- Reactome enrichment results available.\n")
    else:
        lines.append("- Reactome: pending local enrichment TSV.\n")
    # gnomAD constraint metrics
    if gnomad_constraint:
        lines.append("- gnomAD gene-level constraint (by_gene/by_transcript):\n")
        items = []
        for k in ['loeuf','oe_lof','oe_mis','oe_syn','lof_z','mis_z','syn_z']:
            if k in gnomad_constraint and gnomad_constraint[k] is not None:
                items.append(f"{k}={gnomad_constraint[k]}")
        if items:
            lines.append("  - " + ", ".join(items) + "\n")
        lines.append(f"  - Source: {gnomad_constraint.get('constraint_version','n/a')}\n")
    # Prediction and conservation (MyVariant/dbNSFP)
    if (out / 'myvariant_med12_variants.tsv').exists():
        lines.append("- dbNSFP predictors (CADD/REVEL/SIFT/PolyPhen) integrated.\n")
    else:
        lines.append("- Predictors (dbNSFP): pending fetch.\n")
    if (out / 'myvariant_d100.tsv').exists():
        lines.append("- D100 substitutions from dbNSFP available (myvariant_d100.tsv).\n")
    # Expression
    if (out / 'gtex_med12_tpm.tsv').exists():
        lines.append("- GTEx tissue expression available.\n")
    else:
        lines.append("- GTEx: pending local file.\n")
    if (out / 'scrna_med12_by_celltype.tsv').exists():
        lines.append("- scRNA cell-type expression available.\n")
    else:
        lines.append("- scRNA: pending local file.\n")

    lines.append("\n## Family/Module Overview\n")
    if (out / 'family_summary.tsv').exists():
        lines.append("- Family summary and high-risk fraction plot available (family_summary.tsv, family_frac_ge_0_9.png).\n")
    else:
        lines.append("- Family AlphaMissense TSVs pending (run family fetchers).\n")
    if (out / 'family_violin.png').exists():
        lines.append("- Score distribution across family/module (family_violin.png).\n")
    if (out / 'family_aligned_D100_heatmap.png').exists():
        lines.append("- D100-aligned AM mean across MED12 vs MED12L (family_aligned_D100_heatmap.png).\n")
        lines.append("  - Mapping JSON: med12l_mapping_d100.json\n")
    if (out / 'family_class_stacked.png').exists():
        lines.append("- Class composition (100% stacked) (family_class_stacked.png).\n")
    if (out / 'family_perpos_frac0.9_overlay.png').exists():
        lines.append("- Normalized high-risk profile overlay (family_perpos_frac0.9_overlay.png).\n")

    # Additional AlphaMissense visuals
    lines.append("\n## Additional AlphaMissense Visuals\n")
    if (out / 'sliding_window_profiles.png').exists():
        lines.append("- Sliding-window profiles available (sliding_window_profiles.png).\n")
    if (out / 'score_vs_distance_from_100.png').exists():
        lines.append("- Distance-to-D100 trend (score_vs_distance_from_100.png).\n")
    if (out / 'interactive_overview.html').exists():
        lines.append("- Interactive overview (interactive_overview.html).\n")
    # Constraint overlays
    if (out / 'overlay_am_ccr_mtr.png').exists():
        lines.append("- Overlay AM+CCR+MTR full (overlay_am_ccr_mtr.png) and zoom (overlay_am_ccr_mtr_zoom.png).\n")
    if (out / 'ccr_MED12_hist.png').exists():
        lines.append("- CCR segment-level distribution for MED12 (ccr_MED12_hist.png).\n")

    # Pathway / network visuals
    lines.append("\n## Pathway and Network\n")
    if (out / 'reactome_top15_bar.png').exists():
        lines.append("- Reactome enrichment top terms (reactome_top15_bar.png).\n")
    if (out / 'string_network_mediator.png').exists():
        lines.append("- STRING neighborhood (mediator highlighted) (string_network_mediator.png).\n")

    # ClinVar disease terms (FCD/epilepsy)
    lines.append("\n## ClinVar Disease Terms (MED12)\n")
    if (out / 'clinvar_med12_disease_terms.tsv').exists():
        lines.append("- Term counts: clinvar_med12_disease_terms.tsv\n")
    if (out / 'clinvar_med12_epilepsy_fcd.tsv').exists():
        lines.append("- Epilepsy/FCD filtered: clinvar_med12_epilepsy_fcd.tsv\n")
    if (out / 'clinvar_lollipop_med12.png').exists():
        lines.append("- ClinVar lollipop (by significance): clinvar_lollipop_med12.png.\n")

    # HPA single-cell expression
    lines.append("\n## Single-Cell Expression (HPA)\n")
    if (out / 'hpa_single_cell_MED12.tsv').exists():
        lines.append("- HPA single cell type expression parsed (hpa_single_cell_MED12.tsv).\n")
    if (out / 'hpa_med12_sc_type_bar.png').exists():
        lines.append("- Top cell types bar (hpa_med12_sc_type_bar.png).\n")
    if (out / 'hpa_med12_sc_brain_bar.png').exists():
        lines.append("- Brain-related cell types bar (hpa_med12_sc_brain_bar.png).\n")
    if (out / 'hpa_med12_sc_major_groups.png').exists():
        lines.append("- Major cell-type groups (hpa_med12_sc_major_groups.png).\n")
    # Family single-cell
    if (out / 'hpa_family_sc_brain_heatmap.png').exists():
        lines.append("- Family brain-related heatmap (hpa_family_sc_brain_heatmap.png).\n")
    if (out / 'hpa_family_sc_major_groups.png').exists():
        lines.append("- Family major groups bar (hpa_family_sc_major_groups.png).\n")

    # BrainSpan summary
    lines.append("\n## BrainSpan Developmental/Regional Expression\n")
    if (out / 'brainspan_MED12_top_structures.png').exists():
        lines.append("- Top brain structures (median) (brainspan_MED12_top_structures.png).\n")
    if (out / 'brainspan_MED12_dev_curve.png').exists():
        lines.append("- Developmental trajectory (brainspan_MED12_dev_curve.png).\n")
    if (out / 'brainspan_MED12_region_age_heatmap.png').exists():
        lines.append("- Structures × age bins heatmap (brainspan_MED12_region_age_heatmap.png).\n")


    report_path = out / 'integrative_report.md'
    report_path.write_text("\n".join(lines), encoding='utf-8')
    print('Integrative report ->', report_path)


if __name__ == '__main__':
    main()
