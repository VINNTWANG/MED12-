"""
Offline-friendly expression integration.

Expected optional local inputs under ./data as configured in config.yaml:
- GTEx tissue TPM: columns: tissue, tpm
- scRNA cell-type expression: columns: cell_type, expr
"""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from utils_config import load_config


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def barplot(df: pd.DataFrame, x: str, y: str, title: str, out_path: Path):
    df_plot = df.sort_values(y, ascending=False)
    plt.figure(figsize=(8, 4))
    plt.bar(df_plot[x], df_plot[y], color='#4C78A8')
    plt.xticks(rotation=90)
    plt.ylabel(y)
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()


def main():
    cfg = load_config()
    out = Path(cfg['out_dir'])
    ensure_out(out)
    ext = cfg.get('external', {})

    gtex_path = Path(ext.get('gtex_tpm_by_tissue', ''))
    if gtex_path and gtex_path.exists():
        gtex = pd.read_csv(gtex_path, sep='\t|,', engine='python')
        cols = {c.lower(): c for c in gtex.columns}
        tissue = cols.get('tissue') or list(gtex.columns)[0]
        tpm = cols.get('tpm') or list(gtex.columns)[1]
        gtex2 = gtex[[tissue, tpm]].copy()
        gtex2.columns = ['tissue', 'tpm']
        gtex2.to_csv(out / 'gtex_med12_tpm.tsv', sep='\t', index=False)
        barplot(gtex2, 'tissue', 'tpm', 'GTEx MED12 expression by tissue', out / 'gtex_med12_tpm_bar.png')
        print('GTEx summary ->', out / 'gtex_med12_tpm.tsv')
    else:
        print('GTEx file not found, skip.')

    scrna_path = Path(ext.get('scrna_celltype_expr', ''))
    if scrna_path and scrna_path.exists():
        sc = pd.read_csv(scrna_path, sep='\t|,', engine='python')
        cols = {c.lower(): c for c in sc.columns}
        ct = cols.get('cell_type') or list(sc.columns)[0]
        expr = cols.get('expr') or list(sc.columns)[1]
        sc2 = sc[[ct, expr]].copy()
        sc2.columns = ['cell_type', 'expr']
        sc2.to_csv(out / 'scrna_med12_by_celltype.tsv', sep='\t', index=False)
        barplot(sc2, 'cell_type', 'expr', 'scRNA MED12 expression by cell type', out / 'scrna_med12_by_celltype_bar.png')
        print('scRNA summary ->', out / 'scrna_med12_by_celltype.tsv')
    else:
        print('scRNA file not found, skip.')


if __name__ == '__main__':
    main()
