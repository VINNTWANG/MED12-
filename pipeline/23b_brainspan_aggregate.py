from pathlib import Path
import zipfile
import io
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def find_matrix_csv(zf: zipfile.ZipFile) -> str | None:
    # Prefer names containing both 'gene' and 'matrix'
    names = zf.namelist()
    cand = [n for n in names if n.lower().endswith('.csv')]
    for n in cand:
        ln = n.lower()
        if 'gene' in ln and 'matrix' in ln:
            return n
    return max(cand, key=lambda n: zf.getinfo(n).file_size) if cand else None


def parse_age_to_weeks(txt: str) -> float | None:
    s = str(txt).strip().lower()
    if not s:
        return None
    # common forms: '21 pcw', '1 yr', '3 yrs', '6 mos', '10 months'
    if 'pcw' in s:  # post-conception weeks
        m = re.findall(r"([0-9]+\.?[0-9]*)", s)
        if m:
            return float(m[0])
    if 'yr' in s or 'year' in s:
        m = re.findall(r"([0-9]+\.?[0-9]*)", s)
        if m:
            return float(m[0]) * 52.0
    if 'mo' in s or 'month' in s:
        m = re.findall(r"([0-9]+\.?[0-9]*)", s)
        if m:
            return float(m[0]) * 4.345
    # fallback digits only
    m = re.findall(r"([0-9]+\.?[0-9]*)", s)
    if m:
        return float(m[0])
    return None


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)

    zip_path = base/'data'/'brainspan'/'genes_matrix_csv.zip'
    rows_md_path = base/'data'/'brainspan'/'rows_metadata.csv'
    cols_md_path = base/'data'/'brainspan'/'columns_metadata.csv'
    if not zip_path.exists():
        print('genes_matrix_csv.zip not found under pipeline/data/brainspan')
        return

    with zipfile.ZipFile(zip_path, 'r') as zf:
        name = find_matrix_csv(zf)
        if not name:
            print('No matrix CSV found in zip')
            return
        mx = pd.read_csv(io.BytesIO(zf.read(name)), low_memory=False)
        # Try to fetch metadata from zip if external files missing
        rows_md_bytes = None
        cols_md_bytes = None
        if not rows_md_path.exists():
            cand = [n for n in zf.namelist() if n.lower().endswith('rows_metadata.csv')]
            if cand:
                rows_md_bytes = zf.read(cand[0])
        if not cols_md_path.exists():
            cand = [n for n in zf.namelist() if n.lower().endswith('columns_metadata.csv')]
            if cand:
                cols_md_bytes = zf.read(cand[0])

    # Load metadata from file or from zip bytes
    if rows_md_path.exists():
        rows_md = pd.read_csv(rows_md_path)
    elif rows_md_bytes is not None:
        rows_md = pd.read_csv(io.BytesIO(rows_md_bytes))
    else:
        print('rows_metadata.csv not found (neither external nor inside zip)')
        return
    if cols_md_path.exists():
        cols_md = pd.read_csv(cols_md_path)
    elif cols_md_bytes is not None:
        cols_md = pd.read_csv(io.BytesIO(cols_md_bytes))
    else:
        print('columns_metadata.csv not found (neither external nor inside zip)')
        return

    # Identify MED12 row by rows_metadata gene symbol / ensembl
    rows_cols = {c.lower(): c for c in rows_md.columns}
    sym_col = rows_cols.get('gene_symbol') or rows_cols.get('symbol') or next((c for c in rows_md.columns if 'symbol' in c.lower()), None)
    ens_col = next((c for c in rows_md.columns if 'ensembl' in c.lower()), None)
    mask = pd.Series([False]*len(rows_md))
    if sym_col:
        mask |= rows_md[sym_col].astype(str).str.upper()=='MED12'
    if ens_col:
        mask |= rows_md[ens_col].astype(str).str.upper().str.contains('ENSG00000184634')
    if not mask.any():
        print('MED12 not found in rows metadata; columns:', list(rows_md.columns)[:10])
        return
    row_idx = mask[mask].index[0]

    # Extract expression vector for MED12 row; assume first column is row id if non-numeric
    mx_vals = mx
    n_samples = len(cols_md)
    n_cols = mx.shape[1]
    # Heuristic alignment: try to make columns count match samples
    if n_cols == n_samples:
        mx_vals = mx
    elif n_cols - 1 == n_samples:
        mx_vals = mx.iloc[:, 1:]
    elif n_cols - 2 == n_samples:
        mx_vals = mx.iloc[:, 2:]
    else:
        # fallback: drop first non-numeric column if present
        if not np.issubdtype(mx.dtypes.iloc[0], np.number):
            mx_vals = mx.iloc[:, 1:]
        # final fallback: trim to last n_samples columns if still mismatched
        if mx_vals.shape[1] != n_samples:
            mx_vals = mx_vals.iloc[:, -n_samples:]
    if row_idx >= len(mx_vals):
        print('Row index exceeds matrix rows; sizes:', len(mx_vals), len(rows_md))
        return
    expr = mx_vals.iloc[row_idx, :].astype(float).values

    # Align columns metadata by order
    if len(cols_md) != len(expr):
        print('Columns metadata length does not match after alignment:', len(cols_md), len(expr))
        return
    cols = cols_md.copy()
    # Derive structure and age
    cdict = {c.lower(): c for c in cols.columns}
    structure = cdict.get('structure_acronym') or cdict.get('structure') or cdict.get('structure_name') or next((c for c in cols.columns if 'structure' in c.lower()), None)
    age_col = cdict.get('age') or cdict.get('age_label') or next((c for c in cols.columns if 'age' in c.lower()), None)
    cols['structure'] = cols[structure].astype(str) if structure else pd.Series(['NA']*len(cols))
    cols['age_txt'] = cols[age_col].astype(str) if age_col else pd.Series(['']*len(cols))
    cols['age_weeks'] = cols['age_txt'].apply(parse_age_to_weeks)
    cols['expr'] = expr
    cols.to_csv(out/'brainspan_MED12_sample_level.tsv', sep='\t', index=False)

    # Region aggregation: median by structure
    reg = cols.groupby('structure', dropna=False)['expr'].median().sort_values(ascending=False).reset_index()
    reg.to_csv(out/'brainspan_MED12_by_structure.tsv', sep='\t', index=False)
    top = reg.head(20)
    plt.figure(figsize=(10, 6.5))
    plt.barh(top['structure'][::-1], top['expr'][::-1], color='#4C78A8')
    plt.xlabel('Median expression')
    plt.title('BrainSpan MED12: top brain structures (median)')
    plt.grid(axis='x', color='#f0f0f0')
    plt.tight_layout()
    p1 = out/'brainspan_MED12_top_structures.png'
    plt.savefig(p1, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p1.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p1.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()

    # Developmental curve (overall and cortex-like if available)
    df_age = cols.dropna(subset=['age_weeks']).copy()
    df_age = df_age.sort_values('age_weeks')
    plt.figure(figsize=(10.5, 4.6))
    plt.plot(df_age['age_weeks'], df_age['expr'], '.', alpha=0.35, color='#9ecae1', label='samples')
    # smooth median and IQR in bins
    bins = np.linspace(df_age['age_weeks'].min(), df_age['age_weeks'].max(), 24)
    df_age['bin'] = pd.cut(df_age['age_weeks'], bins=bins, include_lowest=True)
    grp = df_age.groupby('bin')['expr']
    med = grp.median()
    q25 = grp.quantile(0.25)
    q75 = grp.quantile(0.75)
    x = [b.mid for b in med.index.categories]
    # IQR band
    plt.fill_between(x, q25.values, q75.values, color='#c6dbef', alpha=0.35, label='IQR (bins)')
    # median line
    plt.plot(x, med.values, '-', color='#08519c', lw=2.2, label='median (bins)')
    plt.xlabel('Age (weeks, approx)')
    plt.ylabel('Expression')
    plt.title('BrainSpan MED12: developmental trajectory (median + IQR)')
    plt.grid(axis='y', color='#f0f0f0')
    plt.legend(frameon=False)
    plt.tight_layout()
    p2 = out/'brainspan_MED12_dev_curve.png'
    plt.savefig(p2, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p2.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p2.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()

    # Heatmap: structures (top 15) x age bins (quantiles)
    df_heat = cols.dropna(subset=['age_weeks']).copy()
    df_heat['age_bin'] = pd.qcut(df_heat['age_weeks'], q=10, duplicates='drop')
    # limit structures to top 15 by overall median
    top_structs = reg['structure'].head(15).tolist()
    df_heat = df_heat[df_heat['structure'].isin(top_structs)]
    pivot = df_heat.pivot_table(index='structure', columns='age_bin', values='expr', aggfunc='median')
    plt.figure(figsize=(10.5, max(4, 0.42*len(top_structs))))
    import seaborn as sns
    ax = sns.heatmap(pivot, cmap='viridis', linewidths=0.1, linecolor='white', cbar_kws={'label': 'Median expression'})
    plt.title('BrainSpan MED12: structures × age bins (median expr)')
    plt.xlabel('Age quantile bins')
    plt.ylabel('Structure')
    plt.tight_layout()
    p3 = out/'brainspan_MED12_region_age_heatmap.png'
    plt.savefig(p3, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p3.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p3.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()
    print('BrainSpan aggregation ->', p1, p2, p3)


if __name__ == '__main__':
    main()
