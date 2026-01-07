from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.image as mpimg


def ensure_dir(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def panel(figpath: Path, images, titles=None, letters=None, ncols=2, figsize=(12, 8)):
    import math
    n = len(images)
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize)
    if nrows == 1 and ncols == 1:
        axes = [[axes]]
    elif nrows == 1:
        axes = [axes]
    idx = 0
    for r in range(nrows):
        for c in range(ncols):
            ax = axes[r][c] if isinstance(axes[r], list) else axes[r][c]
            ax.axis('off')
            if idx < n:
                path = images[idx]
                if path and Path(path).exists():
                    img = mpimg.imread(path)
                    ax.imshow(img)
                if titles and idx < len(titles) and titles[idx]:
                    ax.set_title(titles[idx], fontsize=10)
                if letters and idx < len(letters) and letters[idx]:
                    ax.text(0.01, 0.98, letters[idx], transform=ax.transAxes, fontsize=14, fontweight='bold', va='top')
            idx += 1
    plt.tight_layout()
    fig.savefig(figpath, dpi=300)
    try:
        fig.savefig(figpath.with_suffix('.svg'))
        fig.savefig(figpath.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close(fig)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    figs = out / 'figures'
    ensure_dir(figs)

    # Unified figure style for publication
    mpl.rcParams.update({
        'figure.dpi': 300,
        'savefig.dpi': 600,
        'font.size': 9,
        'font.family': 'Arial',
        'font.sans-serif': ['Arial'],
        'axes.titlesize': 10,
        'axes.labelsize': 9,
        'legend.fontsize': 8,
        'pdf.fonttype': 42,   # embed fonts as TrueType
        'ps.fonttype': 42,
        'figure.facecolor': 'white',
        'axes.facecolor': 'white',
    })

    # Figure 1: MED12 AlphaMissense overview
    panel(figs/'Figure1_MED12_overview.png',
          images=[out/'sliding_window_profiles.png', out/'plddt_vs_position.png', out/'score_vs_distance_from_100.png', out/'d100_substitutions_bar.png'],
          titles=['Sliding-window profiles', 'AlphaFold pLDDT', 'Distance-to-D100 trend', 'D100 substitutions'],
          letters=['A','B','C','D'], ncols=2, figsize=(12,8))

    # Figure 2: Interactive overview static (fallback to sliding window + scatter if png exists)
    # skip; we keep Figure1 sufficient

    # Figure 3: Family/module comparisons
    panel(figs/'Figure3_Family_compare.png',
          images=[out/'family_class_stacked.png', out/'family_violin.png', out/'family_perpos_frac0.9_overlay.png', out/'family_profile_similarity.png'],
          titles=['Class composition (100% stacked)', 'Distribution (violin)', 'Normalized high-risk overlay (MED12 highlighted)', 'Profile similarity to MED12 (Pearson r)'],
          letters=['A','B','C','D'], ncols=2, figsize=(12,8))

    # Figure 2: Constraint overlays (AM + CCR + MTR)
    panel(figs/'Figure2_Constraint_Overlay.png',
          images=[out/'overlay_am_ccr_mtr.png', out/'overlay_am_ccr_mtr_zoom.png'],
          titles=['Full length', 'Zoom on D100'],
          letters=['A','B'], ncols=2, figsize=(12,5))

    # Figure 4: Network and pathway (+ Epilepsy enrichment)
    panel(figs/'Figure4_Network_Pathway.png',
          images=[out/'string_network_mediator.png', out/'reactome_top15_bar.png', out/'string_panel_enrichment.png'],
          titles=['STRING neighborhood (Mediator highlighted)', 'Reactome enrichment (top)', 'Epilepsy panel enrichment'],
          letters=['A','B','C'], ncols=3, figsize=(15,5))

    # Figure 5: Single-cell expression
    panel(figs/'Figure5_SingleCell.png',
          images=[out/'hpa_med12_sc_brain_bar.png', out/'hpa_med12_sc_major_groups.png', out/'hpa_family_sc_brain_heatmap.png'],
          titles=['MED12 brain-related cell types', 'MED12 major groups', 'Family brain-related heatmap'],
          letters=['A','B','C'], ncols=2, figsize=(12,6))

    # Figure 6: BrainSpan (developmental/region)
    panel(figs/'Figure6_BrainSpan.png',
          images=[out/'brainspan_MED12_top_structures.png', out/'brainspan_MED12_dev_curve.png', out/'brainspan_MED12_region_age_heatmap.png'],
          titles=['Top brain structures (median)', 'Developmental trajectory', 'Structures × age bins heatmap'],
          letters=['A','B','C'], ncols=2, figsize=(12,6))

    # Figure 7: Domains and hotspots
    panel(figs/'Figure7_Domains_Hotspots.png',
          images=[out/'med12_domain_mean_bar.png', out/'med12_domain_fraction_stacked.png', out/'d100_hotspot_significance.png', out/'window_enrichment_scan.png'],
          titles=['Domain means', 'Domain high-risk fractions', 'D100 hotspot significance', 'Window enrichment scan'],
          letters=['A','B','C','D'], ncols=2, figsize=(12,8))

    # Figure 8: Structure (overview + front + zoom)
    panel(figs/'Figure8_Structure.png',
          images=[
              out/'structure_calpha_plddt.png',
              out/'structure_calpha_plddt_front.png',
              out/'structure_neighbors_d100.png'
          ],
          titles=[
              'AlphaFold Cα with pLDDT, CDK8-binding and D100',
              'Front view aligned to D100',
              'D100 local neighborhood (≤10 Å, Cα)'
          ],
          letters=['A','B','C'], ncols=3, figsize=(15,5))

    print('Figures assembled under', figs)


if __name__ == '__main__':
    main()
