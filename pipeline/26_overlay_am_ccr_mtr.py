from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)

    # Inputs
    am_w = out/'sliding_window_profiles_w21.csv'
    ccr = out/'ccr_by_residue.tsv'
    mtr = out/'mtr_by_residue.tsv'
    if not am_w.exists():
        print('Missing sliding_window_profiles_w21.csv. Run 08_sliding_window_profiles.py')
        return
    am = pd.read_csv(am_w)
    # normalize position dtype
    am = am[['position','mean_score_w21','frac_ge_0_9_w21']].copy()
    am['position'] = pd.to_numeric(am['position'], errors='coerce')
    am = am.dropna(subset=['position'])
    am['position'] = am['position'].round().astype(int)
    am = am.rename(columns={'position':'pos'})
    dfs = [am]
    if ccr.exists():
        cc = pd.read_csv(ccr, sep='\t')
        if 'position' in cc.columns:
            cc['position'] = pd.to_numeric(cc['position'], errors='coerce')
            cc = cc.dropna(subset=['position'])
            cc['position'] = cc['position'].round().astype(int)
            cc = cc.rename(columns={'position':'pos'})
        if 'ccr_score' in cc.columns:
            cc['ccr_score'] = pd.to_numeric(cc['ccr_score'], errors='coerce')
        dfs.append(cc[['pos','ccr_score']])
    else:
        cc = None
    if mtr.exists():
        mt = pd.read_csv(mtr, sep='\t')
        if 'position' in mt.columns:
            mt['position'] = pd.to_numeric(mt['position'], errors='coerce')
            mt = mt.dropna(subset=['position'])
            mt['position'] = mt['position'].round().astype(int)
            mt = mt.rename(columns={'position':'pos'})
        if 'mtr_score' in mt.columns:
            mt['mtr_score'] = pd.to_numeric(mt['mtr_score'], errors='coerce')
        dfs.append(mt[['pos','mtr_score']])
    else:
        mt = None
    # Merge by position (outer to preserve full range)
    from functools import reduce
    df = reduce(lambda l,r: pd.merge(l, r, on='pos', how='outer'), dfs)
    df = df.sort_values('pos').rename(columns={'pos':'position'})

    # Full-length overlay (3 rows)
    fig, axes = plt.subplots(3, 1, figsize=(12, 8), sharex=True)
    ax = axes[0]
    ax.plot(df['position'], df['mean_score_w21'], color='#1f77b4', lw=1.3, label='AM mean (w=21)')
    ax2 = ax.twinx()
    ax2.plot(df['position'], df['frac_ge_0_9_w21'], color='#d62728', lw=1.0, alpha=0.7, label='Frac ≥ 0.9 (w=21)')
    ax.axvline(100, color='red', ls='--', lw=1)
    ax.set_ylabel('AM mean')
    ax2.set_ylabel('Frac ≥ 0.9')
    ax.set_title('AlphaMissense + CCR + MTR (full length)')

    ax = axes[1]
    if cc is not None and 'ccr_score' in df.columns:
        m = df['ccr_score'].notna()
        if m.any():
            ax.plot(df.loc[m, 'position'], df.loc[m, 'ccr_score'], color='#2ca02c', lw=1.2)
        else:
            ax.text(0.02, 0.85, 'No CCR data after merge', transform=ax.transAxes, fontsize=9, color='#666666')
    ax.axvline(100, color='red', ls='--', lw=1)
    ax.set_ylabel('CCR score')

    ax = axes[2]
    if mt is not None and 'mtr_score' in df.columns:
        m2 = df['mtr_score'].notna()
        if m2.any():
            ax.plot(df.loc[m2, 'position'], df.loc[m2, 'mtr_score'], color='#9467bd', lw=1.2)
        else:
            ax.text(0.02, 0.85, 'No MTR data after merge', transform=ax.transAxes, fontsize=9, color='#666666')
    ax.axvline(100, color='red', ls='--', lw=1)
    ax.set_ylabel('MTR')
    ax.set_xlabel('Residue position')

    plt.tight_layout()
    p = out/'overlay_am_ccr_mtr.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()

    # Zoom window around D100
    zoom = df[(df['position']>=60) & (df['position']<=140)].copy()
    fig, axes = plt.subplots(3, 1, figsize=(12, 8), sharex=True)
    ax = axes[0]
    ax.plot(zoom['position'], zoom['mean_score_w21'], color='#1f77b4', lw=1.3)
    ax2 = ax.twinx()
    ax2.plot(zoom['position'], zoom['frac_ge_0_9_w21'], color='#d62728', lw=1.0, alpha=0.7)
    ax.axvline(100, color='red', ls='--', lw=1)
    ax.set_ylabel('AM mean')
    ax.set_title('AlphaMissense + CCR + MTR (zoom on D100)')

    ax = axes[1]
    if cc is not None and 'ccr_score' in zoom.columns:
        ax.plot(zoom['position'], zoom['ccr_score'], color='#2ca02c', lw=1.2)
    ax.axvline(100, color='red', ls='--', lw=1)
    ax.set_ylabel('CCR score')

    ax = axes[2]
    if mt is not None and 'mtr_score' in zoom.columns:
        ax.plot(zoom['position'], zoom['mtr_score'], color='#9467bd', lw=1.2)
    ax.axvline(100, color='red', ls='--', lw=1)
    ax.set_ylabel('MTR')
    ax.set_xlabel('Residue position')

    plt.tight_layout()
    pz = out/'overlay_am_ccr_mtr_zoom.png'
    plt.savefig(pz, dpi=300)
    try:
        plt.savefig(pz.with_suffix('.svg'))
        plt.savefig(pz.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('Overlay figures ->', p, 'and', pz)


if __name__ == '__main__':
    main()
