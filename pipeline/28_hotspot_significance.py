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
    flag = (am['position']>=100-half) & (am['position']<=100+half)
    obs = int((am.loc[flag,'mean_score']>=0.9).sum())
    max_pos = int(am['position'].max())
    counts = []
    rng = np.random.default_rng(1)
    trials = 5000
    for _ in range(trials):
        c = rng.integers(low=1+half, high=max_pos-half)
        f = (am['position']>=c-half) & (am['position']<=c+half)
        counts.append(int((am.loc[f,'mean_score']>=0.9).sum()))
    counts = np.array(counts)
    p_emp = float((counts>=obs).mean())
    plt.figure(figsize=(6.8,3.6))
    plt.hist(counts, bins=range(counts.min(), counts.max()+2), color='#c6dbef', edgecolor='white')
    plt.axvline(obs, color='#D73027', lw=2, label=f'Observed = {obs}')
    plt.xlabel('Count of positions ≥0.9 within window (W=21)')
    plt.ylabel('Frequency (permutations)')
    plt.title('D100 local enrichment (empirical)')
    # annotate p-value
    plt.text(0.98, 0.92, f"p = {p_emp:.3g}", transform=plt.gca().transAxes, ha='right', va='top', fontsize=10)
    plt.grid(axis='y', color='#f0f0f0')
    plt.legend(frameon=False, loc='upper left')
    plt.tight_layout()
    p = out/'d100_hotspot_significance.png'
    plt.savefig(p, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()
    (out/'d100_hotspot_p.txt').write_text(f'empirical_p={p_emp}\nobserved_count={obs}\nwindow={W}\n', encoding='utf-8')
    print('Hotspot significance ->', p)


if __name__ == '__main__':
    main()
