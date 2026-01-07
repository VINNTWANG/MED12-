from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


def load_family():
    # Minimal YAML list parser for family.yaml (handles '- key: value' blocks)
    path = Path(__file__).with_name('family.yaml')
    entries = []
    cur = None
    with open(path, 'r', encoding='utf-8') as f:
        for raw in f:
            line = raw.rstrip('\n')
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            if s.startswith('family:'):
                continue
            if s.startswith('- '):
                # Start new entry
                if cur:
                    entries.append(cur)
                cur = {}
                # Inline key on same line?
                rest = s[2:].strip()
                if rest:
                    if ':' in rest:
                        k, v = rest.split(':', 1)
                        cur[k.strip()] = v.strip().strip('\"\'')
                continue
            if ':' in s and cur is not None:
                k, v = s.split(':', 1)
                cur[k.strip()] = v.strip().strip('\"\'')
    if cur:
        entries.append(cur)
    return entries


def read_am(tsv: Path) -> pd.DataFrame:
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    cols = [c.strip() for c in header.split('\t')]
    df = pd.read_csv(tsv, sep='\t', comment='#', names=cols)
    df.columns = [c.strip().lstrip('# ').strip() for c in df.columns]
    return df


def summarize_df(df: pd.DataFrame) -> dict:
    s = df['pathogenicity score']
    return {
        'n_variants': int(s.shape[0]),
        'mean': float(s.mean()),
        'median': float(s.median()),
        'frac_ge_0_7': float((s >= 0.7).mean()),
        'frac_ge_0_9': float((s >= 0.9).mean()),
    }


def main():
    base = Path(__file__).parent
    out_dir = (base / 'out').resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    fam = load_family()
    rows = []
    dist = []
    for entry in fam:
        gene = entry['gene']
        tsv = (base / Path(entry['path'])).resolve()
        if not tsv.exists():
            print('Skip (missing):', gene, tsv)
            continue
        df = read_am(tsv)
        sm = summarize_df(df)
        sm['gene'] = gene
        rows.append(sm)
        d = df[['pathogenicity score']].copy()
        d['gene'] = gene
        dist.append(d)

    if not rows:
        print('No family datasets found. Place AlphaMissense TSVs under pipeline/data/alphamissense/.')
        return

    summary = pd.DataFrame(rows)
    summary = summary[['gene', 'n_variants', 'mean', 'median', 'frac_ge_0_7', 'frac_ge_0_9']]
    summary.to_csv(out_dir / 'family_summary.tsv', sep='\t', index=False)

    # Bar: frac >= 0.9
    plt.figure(figsize=(8, 4))
    x = np.arange(len(summary))
    plt.bar(x, summary['frac_ge_0_9'], color=['#D73027' if g=='MED12' else '#4C78A8' for g in summary['gene']])
    plt.xticks(x, summary['gene'], rotation=0)
    plt.ylabel('Fraction >= 0.9')
    plt.title('AlphaMissense high-risk fraction across MED12 family/module')
    plt.tight_layout()
    outp = out_dir / 'family_frac_ge_0_9.png'
    plt.savefig(outp, dpi=300)
    try:
        plt.savefig(outp.with_suffix('.svg'))
        plt.savefig(outp.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()

    # Violin of distributions
    dist_df = pd.concat(dist, ignore_index=True)
    import seaborn as sns
    plt.figure(figsize=(9, 4))
    sns.violinplot(data=dist_df, x='gene', y='pathogenicity score', inner='quartile', cut=0, palette='Set2')
    plt.title('AlphaMissense score distributions across family/module')
    plt.tight_layout()
    outp2 = out_dir / 'family_violin.png'
    plt.savefig(outp2, dpi=300)
    try:
        plt.savefig(outp2.with_suffix('.svg'))
        plt.savefig(outp2.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()

    print('Family comparison outputs ->', out_dir)


if __name__ == '__main__':
    main()
