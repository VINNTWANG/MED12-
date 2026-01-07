from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    perpos_path = out/'med12_alphamissense_per_position.csv'
    domains_path = out/'domains_parsed.tsv'
    if not perpos_path.exists():
        print('med12_alphamissense_per_position.csv not found; run 01_prepare_alphamissense.py')
        return
    if not domains_path.exists():
        # try to generate
        try:
            import subprocess
            subprocess.run(['python', str(base/'04_domains_map.py')], check=False)
        except Exception:
            pass
    dom = None
    if domains_path.exists():
        try:
            dom = pd.read_csv(domains_path, sep='\t')
        except Exception:
            dom = None
    if dom is None or dom.empty:
        # fallback to hard-coded domains
        dom = pd.DataFrame({
            'Domain': ['CDK8 binding','LCEWAV','PQL','OPA'],
            'Start': [30,286,1820,2051],
            'End':   [141,757,2019,2177]
        })

    df = pd.read_csv(perpos_path)
    # dom already loaded or fallback created
    # sanitize
    dom = dom.dropna(subset=['Start','End'])
    dom['Start'] = dom['Start'].astype(int)
    dom['End'] = dom['End'].astype(int)
    # assign domain to each position
    ann = []
    for _, r in dom.iterrows():
        m = df[(df['position']>=r['Start']) & (df['position']<=r['End'])].copy()
        if m.empty:
            continue
        m['Domain'] = str(r['Domain'])
        ann.append(m)
    if ann:
        dfa = pd.concat(ann, ignore_index=True)
    else:
        print('No overlapping positions with domains')
        return
    # compute stats per domain
    grp = dfa.groupby('Domain')
    stats = grp.agg(
        n_pos=('position','count'),
        mean_am=('mean_score','mean'),
        med_am=('mean_score','median'),
        frac_ge_0_9=('mean_score', lambda s: float((s>=0.9).mean())),
        frac_ge_0_7=('mean_score', lambda s: float((s>=0.7).mean())),
    ).reset_index()
    stats.to_csv(out/'med12_domain_stats.tsv', sep='\t', index=False)

    # bar: mean_am by domain (sorted, readable, with optional labels)
    order = stats.sort_values('mean_am', ascending=False)['Domain']
    plt.figure(figsize=(9, 4.6))
    ax = sns.barplot(data=stats, x='Domain', y='mean_am', order=order, color='#4C78A8')
    plt.xticks(rotation=45, ha='right')
    plt.ylabel('Mean per-position AlphaMissense')
    plt.title('MED12 domain-level AlphaMissense mean')
    plt.ylim(0, 1.0)
    plt.grid(axis='y', color='#f0f0f0')
    # annotate values if few domains
    if len(stats) <= 12:
        for p in ax.patches:
            val = p.get_height()
            ax.text(p.get_x() + p.get_width()/2, val + 0.02, f"{val:.2f}", ha='center', va='bottom', fontsize=8)
    plt.tight_layout()
    p1 = out/'med12_domain_mean_bar.png'
    plt.savefig(p1, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p1.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p1.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()

    # stacked bar: fraction thresholds
    plt.figure(figsize=(9, 4.6))
    idx = np.arange(len(stats))
    stats_ord = stats.set_index('Domain').loc[order]
    b1 = plt.bar(idx, stats_ord['frac_ge_0_9'], color='#D73027', label='≥0.9')
    b2 = plt.bar(idx, stats_ord['frac_ge_0_7']-stats_ord['frac_ge_0_9'], bottom=stats_ord['frac_ge_0_9'], color='#7570B3', label='0.7–0.9')
    plt.xticks(idx, order, rotation=45, ha='right')
    plt.ylabel('Proportion of positions')
    plt.title('MED12 domain-level high-risk fractions')
    plt.ylim(0, 1.0)
    plt.grid(axis='y', color='#f0f0f0')
    plt.legend(frameon=False, loc='upper right')
    plt.tight_layout()
    p2 = out/'med12_domain_fraction_stacked.png'
    plt.savefig(p2, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p2.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p2.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()
    print('Domain stats ->', out/'med12_domain_stats.tsv')


if __name__ == '__main__':
    main()
