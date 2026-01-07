from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def parse_gene_csv(path: Path) -> pd.DataFrame | None:
    # MTR per-gene CSVs from MTR-Viewer are typically tab-delimited with quotes
    df = pd.read_csv(path, sep='\t')
    cols = {c.lower(): c for c in df.columns}
    # Try to find protein position and MTR score columns
    pos_col = None
    for k in cols:
        if ('protein' in k and 'pos' in k) or k in ('protein_position','protein position'):
            pos_col = cols[k]; break
        if k in ('aa_pos','position'):
            pos_col = cols[k]; break
    score_col = None
    for k in cols:
        if k.strip('"') in ('MTR','mtr','mtr_score','mtr_score_approx') or ('mtr' in k and 'percent' not in k):
            score_col = cols[k]; break
    if pos_col is None:
        # try other possibilities
        for k in cols:
            if any(x in k for x in ['residue','aa_pos','aapos','amino']) and 'percent' not in k:
                pos_col = cols[k]; break
    if score_col is None:
        # pick first numeric column whose name contains 'mtr'
        for c in df.columns:
            if 'mtr' in c.lower():
                score_col = c; break
    if pos_col is None or score_col is None:
        # print columns for debugging
        print('MTR CSV columns:', list(df.columns))
        return None
    sub = df[[pos_col, score_col]].copy()
    sub.columns = ['position','mtr_score']
    # Keep valid numeric
    sub = sub[pd.to_numeric(sub['position'], errors='coerce').notna() & pd.to_numeric(sub['mtr_score'], errors='coerce').notna()].copy()
    sub['position'] = sub['position'].astype(int)
    sub['mtr_score'] = sub['mtr_score'].astype(float)
    return sub.sort_values('position')


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    data_dir = base/'data'/'constraint'
    csvs = list(data_dir.glob('mtr_*.csv'))
    if not csvs:
        print('No per-gene MTR CSVs found under pipeline/data/constraint (expected mtr_<GENE>.csv)')
        return
    # Prefer MED12
    med12_csv = next((p for p in csvs if p.stem.lower()=='mtr_med12'), None)
    target = med12_csv or csvs[0]
    df = parse_gene_csv(target)
    if df is None or df.empty:
        print('Could not parse per-gene MTR CSV:', target)
        return
    df.to_csv(out/'mtr_by_residue.tsv', sep='\t', index=False)
    plt.figure(figsize=(10,3))
    plt.plot(df['position'], df['mtr_score'], color='#9467bd', lw=1.2)
    plt.axvline(100, color='red', ls='--', lw=1)
    plt.xlabel('Residue position')
    plt.ylabel('MTR')
    plt.title('MTR across MED12 (from per-gene CSV)')
    plt.tight_layout()
    p = out/'mtr_by_residue.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('Per-gene MTR parsed ->', out/'mtr_by_residue.tsv')


if __name__ == '__main__':
    main()
