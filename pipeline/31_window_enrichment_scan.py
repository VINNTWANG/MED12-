from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    am = pd.read_csv(out/'med12_alphamissense_per_position.csv')
    W = 21
    half = W//2
    max_pos = int(am['position'].max())
    series = []
    am['ge90'] = am['mean_score'] >= 0.9
    ge90 = am.set_index('position')['ge90']
    pos_all = am['position']
    rng = np.random.default_rng(2)
    trials = 2000
    centers = pos_all[(pos_all>=1+half) & (pos_all<=max_pos-half)]
    for c in centers:
        f = (pos_all>=c-half) & (pos_all<=c+half)
        obs = int(am.loc[f, 'ge90'].sum())
        counts = []
        for _ in range(trials):
            rc = rng.integers(low=1+half, high=max_pos-half)
            rf = (pos_all>=rc-half) & (pos_all<=rc+half)
            counts.append(int(am.loc[rf, 'ge90'].sum()))
        counts = np.array(counts)
        p_emp = float((counts>=obs).mean())
        series.append({'position': int(c), 'obs_ge90': obs, 'p_emp': p_emp})
    df = pd.DataFrame(series)
    df.to_csv(out/'window_enrichment_scan.tsv', sep='\t', index=False)
    plt.figure(figsize=(10.5,3.6))
    vals = -np.log10(df['p_emp'].replace(0, np.nan))
    plt.plot(df['position'], vals, color='#2c3e50', lw=1.2)
    # significance thresholds
    import numpy as _np
    for thr, col in [(0.05, '#bdbdbd'), (0.01, '#9e9e9e')]:
        y = -_np.log10(thr)
        plt.axhline(y, color=col, ls='--', lw=0.8)
        plt.text(df['position'].min(), y+0.03, f"p={thr}", color=col, fontsize=8, va='bottom')
    plt.axvline(100, color='#D73027', ls='--', lw=1.2)
    plt.ylabel('-log10(p)')
    plt.xlabel('Window center position (aa)')
    plt.title('Enrichment of high-risk positions across sliding windows (W=21)')
    plt.grid(axis='y', color='#f0f0f0')
    plt.tight_layout()
    p = out/'window_enrichment_scan.png'
    plt.savefig(p, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()
    print('Window enrichment scan ->', p)


if __name__ == '__main__':
    main()
