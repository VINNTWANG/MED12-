import os
import json
import pandas as pd
import numpy as np

from pathlib import Path
from utils_config import load_config


def ensure_out(dirpath: str):
    Path(dirpath).mkdir(parents=True, exist_ok=True)


def read_alphamissense(tsv_path: str) -> pd.DataFrame:
    if not Path(tsv_path).exists():
        raise FileNotFoundError(f"AlphaMissense file not found: {tsv_path}")
    # Robust header handling (file may start with commented header)
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    colnames = [c.strip() for c in header.split('\t')]
    try:
        df = pd.read_csv(tsv_path, sep='\t', comment='#', names=colnames)
    except Exception:
        df = pd.read_csv(tsv_path, sep='\t')
    # Normalize column names
    df.columns = [c.strip().lstrip('# ').strip() for c in df.columns]
    return df


def summarize_per_position(df: pd.DataFrame) -> pd.DataFrame:
    if 'pathogenicity score' not in df.columns or 'position' not in df.columns:
        raise KeyError('Expected columns missing: position, pathogenicity score')
    grp = df.groupby('position')['pathogenicity score']
    summary = pd.DataFrame({
        'n_variants': grp.size(),
        'mean_score': grp.mean(),
        'median_score': grp.median(),
        'max_score': grp.max(),
        'pct_ge_0_7': grp.apply(lambda s: (s >= 0.7).mean()),
        'pct_ge_0_9': grp.apply(lambda s: (s >= 0.9).mean()),
    }).reset_index()
    return summary.sort_values('position')


def overall_summary(df: pd.DataFrame) -> dict:
    s = df['pathogenicity score']
    return {
        'n_total_variants': int(s.shape[0]),
        'mean_score': float(s.mean()),
        'median_score': float(s.median()),
        'pct_ge_0_7': float((s >= 0.7).mean()),
        'pct_ge_0_9': float((s >= 0.9).mean()),
        'positions_covered': int(df['position'].nunique()),
    }


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out_dir = (base / Path(cfg['out_dir'])).resolve()
    ensure_out(out_dir)

    base = Path(__file__).parent
    am_path = (base / Path(cfg['alpha_missense_file'])).resolve()
    df = read_alphamissense(str(am_path))
    per_pos = summarize_per_position(df)
    per_pos.to_csv(out_dir / 'med12_alphamissense_per_position.csv', index=False)

    overall = overall_summary(df)
    with open(out_dir / 'med12_overall_summary.json', 'w', encoding='utf-8') as f:
        json.dump(overall, f, ensure_ascii=False, indent=2)

    # Save a simple QC pivot (optional)
    pivot = df.pivot_table(index='position', values='pathogenicity score', aggfunc=['mean', 'max', 'count'])
    pivot.to_csv(out_dir / 'med12_qc_pivot.csv')

    print('AlphaMissense summary written to', out_dir)


if __name__ == '__main__':
    main()
