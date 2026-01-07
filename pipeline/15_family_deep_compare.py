from pathlib import Path
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def parse_family_yaml(path: Path):
    entries = []
    cur = {}
    for raw in path.read_text(encoding='utf-8').splitlines():
        s = raw.strip()
        if not s or s.startswith('#'):
            continue
        if s.startswith('family:'):
            continue
        if s.startswith('- '):
            if cur:
                entries.append(cur)
                cur = {}
            rest = s[2:].strip()
            if rest and ':' in rest:
                k, v = rest.split(':', 1)
                cur[k.strip()] = v.strip().strip('\"\'')
            continue
        if ':' in s:
            k, v = s.split(':', 1)
            cur[k.strip()] = v.strip().strip('\"\'')
    if cur:
        entries.append(cur)
    return entries


def read_uniprot_len(out_dir: Path, acc: str) -> int | None:
    p = out_dir / f'uniprot_{acc}.json'
    if not p.exists():
        return None
    try:
        obj = json.loads(p.read_text(encoding='utf-8'))
        length = obj.get('sequence', {}).get('length')
        return int(length) if length else None
    except Exception:
        return None


def read_am_perpos(tsv: Path) -> pd.DataFrame:
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    cols = [c.strip() for c in header.split('\t')]
    df = pd.read_csv(tsv, sep='\t', comment='#', names=cols)
    df.columns = [c.strip().lstrip('# ').strip() for c in df.columns]
    grp = df.groupby('position')
    out = pd.DataFrame({
        'position': grp['pathogenicity score'].mean().index,
        'mean_score': grp['pathogenicity score'].mean().values,
        'frac_ge_0_9': (grp['pathogenicity score'].apply(lambda s: (s >= 0.9).mean())).values,
        'frac_ge_0_7': (grp['pathogenicity score'].apply(lambda s: (s >= 0.7).mean())).values,
        'n_var': grp.size().values,
    })
    return out.sort_values('position')


def class_fractions(tsv: Path) -> dict:
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    cols = [c.strip() for c in header.split('\t')]
    df = pd.read_csv(tsv, sep='\t', comment='#', names=cols)
    vc = df['pathogenicity class'].value_counts(normalize=True)
    return {
        'likely_pathogenic': float(vc.get('likely_pathogenic', 0.0)),
        'ambiguous': float(vc.get('ambiguous', 0.0)),
        'likely_benign': float(vc.get('likely_benign', 0.0)),
        'n': int(df.shape[0])
    }


def rolling_centered(series: pd.Series, win=21) -> pd.Series:
    return series.rolling(window=win, center=True, min_periods=max(3, win//3)).mean()


def main():
    base = Path(__file__).parent
    out_dir = (base / 'out').resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    fam = parse_family_yaml(base/'family.yaml')

    # Ensure UniProt metadata for lengths
    miss = False
    for e in fam:
        acc = e.get('uniprot')
        if acc and not (out_dir / f'uniprot_{acc}.json').exists():
            miss = True
    if miss:
        try:
            import subprocess
            subprocess.run(['powershell', '-ExecutionPolicy', 'Bypass', '-File', str(base/'fetch_family_uniprot.ps1')], check=False)
        except Exception:
            pass

    # Build summaries and class stacks
    summary_rows = []
    class_rows = []
    overlay = []
    labels = []
    d100_norm_lines = []  # (label, xnorm)

    # load MED12 perpos for D100 norm
    med12_len = read_uniprot_len(out_dir, 'Q93074') or 2177
    d100_norm_med12 = 100 / med12_len
    mapping_files = {
        'MED12L': out_dir / 'med12l_mapping_d100.json',
        'MED13': out_dir / 'med13_mapping_d100.json',
        'MED13L': out_dir / 'med13l_mapping_d100.json'
    }

    for e in fam:
        gene = e.get('gene'); acc = e.get('uniprot'); rel = e.get('path')
        if not gene or not acc or not rel:
            continue
        tsv = (base/Path(rel)).resolve()
        if not tsv.exists():
            print('Skip missing', gene)
            continue
        # Summary stats
        df = pd.read_csv(tsv, sep='\t', comment='#', names=[
            'Uniprot ACC','Entry name','Gene name','Ensemble id','protein variant','is_snv','a.a.1','position','a.a.2','pathogenicity score','pathogenicity class'
        ])
        s = df['pathogenicity score']
        summary_rows.append({
            'gene': gene,
            'n_variants': int(s.shape[0]),
            'mean': float(s.mean()),
            'median': float(s.median()),
            'frac_ge_0_7': float((s >= 0.7).mean()),
            'frac_ge_0_9': float((s >= 0.9).mean()),
        })
        fr = class_fractions(tsv)
        fr['gene'] = gene
        class_rows.append(fr)

        # Per-position overlay (normalized x)
        perpos = read_am_perpos(tsv)
        L = read_uniprot_len(out_dir, acc) or perpos['position'].max()
        perpos['xnorm'] = perpos['position'] / L
        perpos['frac0.9_w21'] = rolling_centered(perpos['frac_ge_0_9'], win=21)
        overlay.append(perpos[['xnorm','frac0.9_w21']])
        labels.append(gene)

        # D100 mapped lines
        if gene == 'MED12':
            d100_norm_lines.append((gene, d100_norm_med12))
        elif gene in mapping_files and mapping_files[gene].exists():
            try:
                m = json.loads(mapping_files[gene].read_text(encoding='utf-8'))
                tgt_pos = m.get(f'{gene}_pos')
                if tgt_pos:
                    d100_norm_lines.append((gene, float(tgt_pos)/L))
            except Exception:
                pass

    # Write extended summary table
    pd.DataFrame(summary_rows).to_csv(out_dir/'family_table_ext.tsv', sep='\t', index=False)
    pd.DataFrame(class_rows)[['gene','likely_pathogenic','ambiguous','likely_benign','n']].to_csv(out_dir/'family_class_fractions.tsv', sep='\t', index=False)

    # Stacked 100% bar of classes
    if class_rows:
        dfc = pd.DataFrame(class_rows)
        dfc = dfc[['gene','likely_benign','ambiguous','likely_pathogenic']].set_index('gene')
        plt.figure(figsize=(8,4))
        bottom = np.zeros(len(dfc))
        colors = ['#1B9E77','#7570B3','#D73027']
        for i, col in enumerate(dfc.columns):
            plt.bar(dfc.index, dfc[col], bottom=bottom, color=colors[i], label=col)
            bottom += dfc[col].values
        plt.ylabel('Proportion')
        plt.title('Pathogenicity class composition across family/module')
        plt.ylim(0, 1.0)
        # Use a figure-level legend above the axes and reserve top margin to avoid overlap
        fig = plt.gcf()
        handles, labels = plt.gca().get_legend_handles_labels()
        fig.legend(handles, labels, frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.5, 1.02))
        plt.tight_layout(rect=[0, 0, 1, 0.88])
        p_stacked = out_dir/'family_class_stacked.png'
        plt.savefig(p_stacked, dpi=300, bbox_inches='tight')
        try:
            plt.savefig(p_stacked.with_suffix('.svg'), bbox_inches='tight')
            plt.savefig(p_stacked.with_suffix('.pdf'), bbox_inches='tight')
        except Exception:
            pass
        plt.close()

    # Overlay plot of normalized per-position frac>=0.9 (smoothed) – emphasize MED12, keep all genes distinct but subtle
    if overlay:
        import seaborn as sns
        plt.figure(figsize=(10.5,5))
        others = [lab for lab in labels if lab != 'MED12']
        # Generate a muted palette for others; cycle if needed
        pal = sns.color_palette('tab10', n_colors=max(3, len(others)))
        lstyles = ['--', '-.', ':', (0,(1,1))]
        # First draw all others (thin, semi-transparent, varied styles/colors)
        oi = 0
        for (dfp, lab) in zip(overlay, labels):
            if lab == 'MED12':
                continue
            color = pal[oi % len(pal)]
            ls = lstyles[oi % len(lstyles)]
            plt.plot(dfp['xnorm'], dfp['frac0.9_w21'], lw=1.0, alpha=0.45, color=color, ls=ls, label=lab, zorder=1)
            oi += 1
        # Then draw MED12 on top (bold)
        for (dfp, lab) in zip(overlay, labels):
            if lab == 'MED12':
                plt.plot(dfp['xnorm'], dfp['frac0.9_w21'], lw=2.3, alpha=0.98, color='#D73027', label='MED12', zorder=3)
                break
        # Highlight MED12 D100 normalized position as a narrow band
        plt.axvspan(d100_norm_med12-0.02, d100_norm_med12+0.02, color='#fdd0a2', alpha=0.4, zorder=0)
        # Also draw mapped D100 lines (very light for others)
        for lab, x in d100_norm_lines:
            if lab == 'MED12':
                plt.axvline(x, color='#D73027', ls='--', lw=1.2, alpha=0.9)
            else:
                plt.axvline(x, color='#bbbbbb', ls='--', lw=0.6, alpha=0.5)
        plt.xlabel('Normalized position (0..1)')
        plt.ylabel('Frac ≥ 0.9 (w=21)')
        plt.title('Normalized high-risk fraction (≥0.9) across family/module')
        # Legend: keep all genes, but place MED12 first and de-emphasize others via line style
        handles, labels_ = plt.gca().get_legend_handles_labels()
        # de-duplicate while preserving order
        uniq = []
        seen = set()
        for h, l in zip(handles, labels_):
            if l not in seen:
                uniq.append((h, l)); seen.add(l)
        # move MED12 to front
        uniq = sorted(uniq, key=lambda x: (0 if x[1]=='MED12' else 1, x[1]))
        new_h = [h for h,_ in uniq]
        new_l = [l for _,l in uniq]
        plt.legend(new_h, new_l, ncol=4, frameon=False, loc='upper left', bbox_to_anchor=(0.02, 0.98))
        plt.tight_layout()
        plt.savefig(out_dir/'family_perpos_frac0.9_overlay.png', dpi=300, bbox_inches='tight')
        try:
            plt.savefig((out_dir/'family_perpos_frac0.9_overlay.svg'), bbox_inches='tight')
            plt.savefig((out_dir/'family_perpos_frac0.9_overlay.pdf'), bbox_inches='tight')
        except Exception:
            pass
        plt.close()

    # Panel D candidate: Profile similarity to MED12 across full length
    try:
        # Build interpolation grid and per-gene series
        grid = np.linspace(0.0, 1.0, 1000)
        series = {}
        for (dfp, lab) in zip(overlay, labels):
            xn = dfp['xnorm'].to_numpy()
            yn = dfp['frac0.9_w21'].to_numpy()
            m = np.isfinite(xn) & np.isfinite(yn)
            xn = xn[m]; yn = yn[m]
            if len(xn) < 10:
                continue
            # ensure sorted by x
            order = np.argsort(xn)
            xv = xn[order]; yv = yn[order]
            series[lab] = np.interp(grid, xv, yv, left=yv[0], right=yv[-1])
        if 'MED12' in series and len(series) > 1:
            y_med = series['MED12']
            rows = []
            for lab, y in series.items():
                if lab == 'MED12':
                    continue
                # Pearson correlation for shape similarity
                r = float(np.corrcoef(y_med, y)[0,1])
                rows.append({'gene': lab, 'pearson_r': r})
            sdf = pd.DataFrame(rows).sort_values('pearson_r', ascending=False)
            plt.figure(figsize=(6.8, 3.8))
            yidx = np.arange(len(sdf))
            colors = ['#4C78A8' if r >= 0 else '#e0e0e0' for r in sdf['pearson_r']]
            plt.barh(yidx, sdf['pearson_r'], color=colors)
            plt.gca().invert_yaxis()
            plt.yticks(yidx, sdf['gene'])
            plt.xlabel('Pearson r vs MED12 (frac≥0.9 profile)')
            plt.title('Profile similarity to MED12 across family/module')
            plt.tight_layout()
            outp = out_dir / 'family_profile_similarity.png'
            plt.savefig(outp, dpi=300)
            try:
                plt.savefig(outp.with_suffix('.svg'))
                plt.savefig(outp.with_suffix('.pdf'))
            except Exception:
                pass
            plt.close()
    except Exception:
        pass

    print('Family deep compare outputs ->', out_dir)


if __name__ == '__main__':
    main()
