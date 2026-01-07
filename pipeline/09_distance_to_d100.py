from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import spearmanr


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


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out_dir = (base / Path(cfg['out_dir'])).resolve()
    ensure_out(out_dir)
    am = (base / Path(cfg['alpha_missense_file'])).resolve()
    df = read_am(am)
    # Aggregate per position
    g = df.groupby('position')['pathogenicity score']
    dfp = pd.DataFrame({'position': g.mean().index, 'mean_score': g.mean().values, 'max_score': g.max().values})
    dfp['dist_to_100'] = (dfp['position'] - 100).abs()

    # Correlation
    rho, pval = spearmanr(dfp['dist_to_100'], dfp['mean_score'])

    # Per-distance summaries (count/mean/median/IQR)
    summ = dfp.groupby('dist_to_100')['mean_score'].agg(
        count='count', mean='mean', median='median', std='std',
        q25=lambda s: s.quantile(0.25), q75=lambda s: s.quantile(0.75)
    ).reset_index().rename(columns={'dist_to_100': 'distance'})
    maxd = int(summ['distance'].max()) if not summ.empty else 0

    # Prepare jittered scatter to reduce overplotting for identical distances
    rng = np.random.default_rng(42)
    x_jitter = dfp['dist_to_100'].to_numpy(dtype=float) + rng.uniform(-0.15, 0.15, size=len(dfp))

    # Line-based view (smoothed median & mean) with a light 95% CI band for the mean
    # Compute per-distance std and SE for CI
    summ['se'] = (summ['std'] / np.sqrt(summ['count'].replace(0, np.nan))).fillna(0.0)

    def smooth(y: pd.Series, w: int = 7) -> pd.Series:
        return y.rolling(window=w, center=True, min_periods=max(2, w//2)).mean()

    # Use different smoothing windows to improve visual separability
    mean_s = smooth(summ['mean'], w=5)
    # Rolling-median smoothing for the median series
    median_s = summ['median'].rolling(window=9, center=True, min_periods=4).median()
    se_s = smooth(summ['se'], w=5)
    ci_lo = (mean_s - 1.96 * se_s).clip(lower=0, upper=1)
    ci_hi = (mean_s + 1.96 * se_s).clip(lower=0, upper=1)

    fig, ax = plt.subplots(figsize=(8.8, 3.8))
    # CI band behind lines with boundary strokes for clarity
    ax.fill_between(summ['distance'], ci_lo, ci_hi, color='#c6dbef', alpha=0.32, zorder=1, label='95% CI (mean)')
    ax.plot(summ['distance'], ci_lo, color='#9ecae1', lw=0.9, alpha=0.7, zorder=1)
    ax.plot(summ['distance'], ci_hi, color='#9ecae1', lw=0.9, alpha=0.7, zorder=1)
    # primary trend: median (smoothed)
    ax.plot(summ['distance'], median_s, color='#2b8cbe', lw=2.0, alpha=0.95, label='Median (smoothed)', zorder=3)
    # add sparse markers to distinguish visually
    dist_arr = summ['distance'].to_numpy()
    med_arr = median_s.to_numpy()
    step = max(3, int(len(dist_arr)/24))
    mark_idx = np.arange(0, len(dist_arr), step)
    ax.scatter(dist_arr[mark_idx], med_arr[mark_idx], s=16, color='#2b8cbe', edgecolor='white', linewidths=0.4, zorder=4)
    # secondary trend: mean (smoothed, dashed, de-emphasized)
    ax.plot(summ['distance'], mean_s, color='#d62728', lw=1.2, alpha=0.6, ls='--', label='Mean (smoothed)', zorder=2)
    ax.set_xlabel('Distance to D100 (aa)')
    ax.set_ylabel('Mean AlphaMissense score')
    ax.set_xlim(left=0, right=max(1, float(maxd)))
    ax.set_ylim(0, 1)
    ax.grid(axis='y', color='#f0f0f0')
    ax.text(0.99, 0.02, f"Spearman rho={rho:.2f}, p={pval:.1e}", transform=ax.transAxes,
            ha='right', va='bottom', fontsize=9, color='#444444')
    ax.legend(frameon=False, loc='upper right', fontsize=8)
    ax.set_title('Distance-to-D100 trend')
    plt.tight_layout()
    png = out_dir / 'score_vs_distance_from_100.png'
    fig.savefig(png, dpi=300)
    try:
        fig.savefig(png.with_suffix('.svg'))
        fig.savefig(png.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close(fig)
    print('Distance-to-D100 plot saved to', out_dir)


if __name__ == '__main__':
    main()
