from pathlib import Path
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def read_uniprot_seq(json_path: Path):
    obj = json.loads(json_path.read_text(encoding='utf-8'))
    seq = obj.get('sequence', {}).get('value') or obj.get('sequence', {}).get('sequence')
    name = obj.get('uniProtkbId')
    return name, seq


def needleman_wunsch(a: str, b: str, match=1, mismatch=-1, gap=-1):
    n, m = len(a), len(b)
    # Score matrix
    S = np.zeros((n+1, m+1), dtype=int)
    for i in range(1, n+1):
        S[i,0] = S[i-1,0] + gap
    for j in range(1, m+1):
        S[0,j] = S[0,j-1] + gap
    # Fill
    for i in range(1, n+1):
        ai = a[i-1]
        for j in range(1, m+1):
            bj = b[j-1]
            sc = match if ai == bj else mismatch
            S[i,j] = max(S[i-1,j-1] + sc, S[i-1,j] + gap, S[i,j-1] + gap)
    # Traceback
    i, j = n, m
    aln_a = []
    aln_b = []
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            sc = match if a[i-1] == b[j-1] else mismatch
            if S[i,j] == S[i-1,j-1] + sc:
                aln_a.append(a[i-1]); aln_b.append(b[j-1]); i -= 1; j -= 1; continue
        if i > 0 and S[i,j] == S[i-1,j] + gap:
            aln_a.append(a[i-1]); aln_b.append('-'); i -= 1; continue
        aln_a.append('-'); aln_b.append(b[j-1]); j -= 1
    aln_a.reverse(); aln_b.reverse()
    return ''.join(aln_a), ''.join(aln_b)


def build_pos_map(aln_a: str, aln_b: str):
    # returns map from 1-based pos in a -> 1-based pos in b (or None)
    pos_a = 0
    pos_b = 0
    mapping = {}
    for x, y in zip(aln_a, aln_b):
        if x != '-':
            pos_a += 1
        if y != '-':
            pos_b += 1
        if x != '-' and y != '-':
            mapping[pos_a] = pos_b
    return mapping


def per_position_from_am(tsv_path: Path) -> pd.DataFrame:
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    cols = [c.strip() for c in header.split('\t')]
    df = pd.read_csv(tsv_path, sep='\t', comment='#', names=cols)
    df.columns = [c.strip().lstrip('# ').strip() for c in df.columns]
    grp = df.groupby('position')['pathogenicity score']
    return pd.DataFrame({'position': grp.mean().index, 'mean_score': grp.mean().values})


def main():
    base = Path(__file__).parent
    out = (base / 'out').resolve()
    out.mkdir(parents=True, exist_ok=True)

    # Ensure UniProt JSON available for MED12 and targets
    uni_dir = out
    targets = [
        ('MED12L', 'Q7Z3Z5'),
        ('MED13', 'Q9UHV7'),
        ('MED13L', 'Q71SY5'),
    ]
    need = {'MED12':'Q93074'} | {g:a for g,a in targets}
    # Try to ensure files exist by invoking fetcher if missing
    missing = []
    for gene, acc in need.items():
        jp = uni_dir / f'uniprot_{acc}.json'
        if not jp.exists():
            missing.append(acc)
    if missing:
        try:
            import subprocess
            subprocess.run(['powershell', '-ExecutionPolicy', 'Bypass', '-File', str(base / 'fetch_family_uniprot.ps1')], check=False)
        except Exception:
            pass

    med12_name, med12_seq = read_uniprot_seq(uni_dir / 'uniprot_Q93074.json')
    if not med12_seq:
        print('Missing MED12 sequence; cannot align.')
        return
    # Per-position AM (MED12)
    med12_pos = pd.read_csv(out / 'med12_alphamissense_per_position.csv')
    med12_pos = med12_pos[['position', 'mean_score']].rename(columns={'mean_score':'med12_mean'})

    # Build window around D100
    window = list(range(80, 121))
    heat_rows = []
    # First row: MED12 baseline
    heat_rows.append([float(med12_pos.loc[med12_pos['position']==pos, 'med12_mean'].mean()) if (med12_pos['position']==pos).any() else np.nan for pos in window])

    # Iterate targets
    mapping_summary = {}
    for gene, acc in targets:
        # ensure uniprot json exists
        jpath = uni_dir / f'uniprot_{acc}.json'
        if not jpath.exists():
            print('Missing UniProt JSON for', gene)
            continue
        name, seq = read_uniprot_seq(jpath)
        if not seq:
            print('Missing sequence for', gene)
            continue
        aln_a, aln_b = needleman_wunsch(med12_seq, seq)
        m = build_pos_map(aln_a, aln_b)
        # Load target AM TSV (official downloaded)
        tsv = base / f'data/alphamissense/{acc}.tsv'
        if not tsv.exists():
            print('Missing AM TSV for', gene, acc)
            continue
        tgt = per_position_from_am(tsv).rename(columns={'mean_score': f'{gene}_mean'})
        heat_tgt = []
        rows = []
        for pos in window:
            med12_mean = float(med12_pos.loc[med12_pos['position']==pos, 'med12_mean'].mean()) if (med12_pos['position']==pos).any() else np.nan
            mapped = m.get(pos)
            if mapped is not None:
                tmean = float(tgt.loc[tgt['position']==mapped, f'{gene}_mean'].mean()) if (tgt['position']==mapped).any() else np.nan
            else:
                tmean = np.nan
            heat_tgt.append(tmean)
            rows.append({'MED12_pos': pos, 'MED12_mean': med12_mean, f'{gene}_pos': mapped, f'{gene}_mean': tmean})
        pd.DataFrame(rows).to_csv(out / f'family_med12_{gene}_D100_window.tsv', sep='\t', index=False)
        mapping_summary[gene] = {'MED12_pos': 100, f'{gene}_pos': m.get(100)}
        (out / f'{gene.lower()}_mapping_d100.json').write_text(json.dumps(mapping_summary[gene], ensure_ascii=False, indent=2), encoding='utf-8')
        heat_rows.append(heat_tgt)

    # Stack heatmap: rows = MED12 + each target gene
    labels = ['MED12'] + [g for g,_ in targets]
    data = np.array(heat_rows)
    plt.figure(figsize=(len(window)*0.22+2.5, 1.2 + 0.6*len(labels)))
    im = plt.imshow(data, aspect='auto', cmap='viridis', vmin=0, vmax=1)
    plt.yticks(range(len(labels)), labels)
    plt.xticks(ticks=range(0, len(window), 5), labels=[str(window[i]) for i in range(0, len(window), 5)], rotation=0)
    plt.colorbar(im, fraction=0.025, pad=0.02, label='AlphaMissense mean')
    plt.title('Aligned AM mean around MED12 D100 across family/module')
    plt.tight_layout()
    path = out / 'family_aligned_D100_heatmap.png'
    plt.savefig(path, dpi=300)
    try:
        plt.savefig(path.with_suffix('.svg'))
        plt.savefig(path.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('Family alignment heatmap ->', out / 'family_aligned_D100_heatmap.png')

    # Summary bars: window mean and delta (window mean - overall mean) per gene
    try:
        # Compute window means we have in heat_rows; also compute overall means from sequences used
        win_means = {'MED12': float(np.nanmean(heat_rows[0]))}
        overall_means = {}
        # MED12 overall mean from med12_pos
        overall_means['MED12'] = float(med12_pos['med12_mean'].mean())

        # Recompute overall means for targets using per_position_from_am
        for idx, (gene, acc) in enumerate(targets, start=1):
            if idx < len(heat_rows):
                win_means[gene] = float(np.nanmean(heat_rows[idx]))
            # load per-position means to compute overall
            tsv = base / f'data/alphamissense/{acc}.tsv'
            if tsv.exists():
                tgt_pp = per_position_from_am(tsv)
                overall_means[gene] = float(tgt_pp['mean_score'].mean())
        # Build delta = window mean - overall mean
        genes = [g for g,_ in [('MED12','Q93074')] + targets]
        genes = [g for g in genes if g in win_means and g in overall_means]

        # Window mean bar (absolute)
        plt.figure(figsize=(6.8, 3.6))
        vals = [win_means[g] for g in genes]
        cols = ['#D73027' if g=='MED12' else '#4C78A8' for g in genes]
        x = np.arange(len(genes))
        plt.bar(x, vals, color=cols)
        plt.xticks(x, genes)
        plt.ylabel('Mean AM in mapped D100 window')
        plt.title('Mapped D100±20 window mean across family/module')
        plt.tight_layout()
        pbar = out / 'family_d100_window_bar.png'
        plt.savefig(pbar, dpi=300)
        try:
            plt.savefig(pbar.with_suffix('.svg'))
            plt.savefig(pbar.with_suffix('.pdf'))
        except Exception:
            pass
        plt.close()

        # Delta (diverging) bar relative to overall mean (gauge-like around zero)
        deltas = [win_means[g] - overall_means[g] for g in genes]
        plt.figure(figsize=(7.2, 3.8))
        colors = ['#D73027' if d>=0 and g=='MED12' else ('#fb6a4a' if d>=0 else '#6baed6') for g,d in zip(genes, deltas)]
        y = np.arange(len(genes))
        plt.axvline(0, color='#bdbdbd', lw=1)
        plt.barh(y, deltas, color=colors)
        plt.gca().invert_yaxis()
        plt.yticks(y, genes)
        plt.xlabel('Δ mean AM (window − overall)')
        plt.title('Mapped D100±20 window: deviation from gene-wide mean')
        plt.tight_layout()
        pdelta = out / 'family_d100_window_delta.png'
        plt.savefig(pdelta, dpi=300)
        try:
            plt.savefig(pdelta.with_suffix('.svg'))
            plt.savefig(pdelta.with_suffix('.pdf'))
        except Exception:
            pass
        plt.close()
    except Exception:
        pass


if __name__ == '__main__':
    main()
