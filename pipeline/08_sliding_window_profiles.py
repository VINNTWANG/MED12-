from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def read_am(tsv: Path) -> pd.DataFrame:
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    cols = [c.strip() for c in header.split('\t')]
    df = pd.read_csv(tsv, sep='\t', comment='#', names=cols)
    df.columns = [c.strip().lstrip('# ').strip() for c in df.columns]
    return df


def per_position(df: pd.DataFrame) -> pd.DataFrame:
    g = df.groupby('position')['pathogenicity score']
    out = pd.DataFrame({
        'mean_score': g.mean(),
        'max_score': g.max(),
        'frac_ge_0_7': g.apply(lambda s: (s >= 0.7).mean()),
        'frac_ge_0_9': g.apply(lambda s: (s >= 0.9).mean()),
        'n_var': g.size(),
    }).reset_index()
    return out.sort_values('position')


def sliding_window(df_pos: pd.DataFrame, k: int = 21) -> pd.DataFrame:
    # centered rolling
    d = df_pos.set_index('position').sort_index()
    roll = d.rolling(window=k, center=True, min_periods=max(3, k//3)).mean()
    roll = roll.reset_index()
    roll.columns = ['position'] + [f'{c}_w{k}' for c in d.columns]
    return roll


def plot_profiles(df_pos: pd.DataFrame, df_roll: pd.DataFrame, out_png: Path, domains_tsv: Path | None, highlight_pos=100):
    plt.figure(figsize=(12, 5))
    # Lines
    plt.plot(df_roll['position'], df_roll['mean_score_w21'], label='Mean score (w=21)', color='#1f77b4', lw=1.5)
    plt.plot(df_roll['position'], df_roll['frac_ge_0_9_w21'], label='Frac >= 0.9 (w=21)', color='#d62728', lw=1.5)
    plt.plot(df_roll['position'], df_roll['frac_ge_0_7_w21'], label='Frac >= 0.7 (w=21)', color='#9467bd', lw=1.2)
    # Threshold lines
    plt.axhline(0.7, color='#d62728', ls='--', lw=0.8, alpha=0.5)
    plt.axhline(0.3, color='#2ca02c', ls='--', lw=0.8, alpha=0.5)
    # Highlight pos
    if highlight_pos is not None:
        plt.axvline(highlight_pos, color='red', ls=':', lw=1.0)
        y = float(df_pos.loc[df_pos['position'] == highlight_pos, 'mean_score'].mean()) if (df_pos['position'] == highlight_pos).any() else None
        if y is not None:
            plt.scatter([highlight_pos], [y], color='red', zorder=3, s=20)
    # Domains shading
    if domains_tsv and domains_tsv.exists():
        try:
            dom = pd.read_csv(domains_tsv, sep='\t')
            for _, r in dom.iterrows():
                plt.axvspan(r['Start'], r['End'], color='#cccccc', alpha=0.15)
                cx = (r['Start'] + r['End'])/2
                plt.text(cx, 1.02, str(r['Domain']), ha='center', va='bottom', fontsize=8, rotation=0, transform=plt.gca().get_xaxis_transform())
        except Exception:
            pass
    plt.xlabel('Amino acid position')
    plt.ylabel('Score / Fraction')
    plt.title('MED12 AlphaMissense sliding-window profiles')
    plt.legend(loc='upper right', frameon=False)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300)
    try:
        plt.savefig(out_png.with_suffix('.svg'))
        plt.savefig(out_png.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out_dir = (base / Path(cfg['out_dir'])).resolve()
    ensure_out(out_dir)
    am = (base / Path(cfg['alpha_missense_file'])).resolve()
    df = read_am(am)
    dfp = per_position(df)
    dfr = sliding_window(dfp, k=21)
    dom = (out_dir / 'domains_parsed.tsv')
    if not dom.exists():
        # try parse domains now
        try:
            from subprocess import run
            run(['python', str(base / '04_domains_map.py')], check=False)
        except Exception:
            pass
    plot_profiles(dfp, dfr, out_dir / 'sliding_window_profiles.png', dom if dom.exists() else None, highlight_pos=100)
    # Save CSV
    dfr.to_csv(out_dir / 'sliding_window_profiles_w21.csv', index=False)
    print('Sliding window profiles written to', out_dir)


if __name__ == '__main__':
    main()
