from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import zipfile
import io


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def read_hpa_single_cell_zip(zip_path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(zip_path, 'r') as zf:
        # Find the first TSV inside
        name = next((n for n in zf.namelist() if n.endswith('.tsv')), None)
        if not name:
            raise FileNotFoundError('No TSV file inside zip')
        with zf.open(name) as f:
            data = f.read()
    df = pd.read_csv(io.BytesIO(data), sep='\t')
    return df


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base / 'out').resolve()
    ensure_out(out)
    gene = cfg.get('gene', 'MED12')

    # Expect file at pipeline/data/scrna/hpa_single_cell_type.tsv.zip
    zip_path = base / 'data' / 'scrna' / 'hpa_single_cell_type.tsv.zip'
    if not zip_path.exists():
        print('Missing HPA single-cell zip. Please download:')
        print('  https://www.proteinatlas.org/about/download (RNA single cell type)')
        print('Place as pipeline/data/scrna/hpa_single_cell_type.tsv.zip')
        return
    df = read_hpa_single_cell_zip(zip_path)
    cols = set(df.columns)
    # Long format: ['Gene','Gene name','Cell type','nTPM']
    if {'Gene','Gene name','Cell type','nTPM'}.issubset(cols):
        df['Gene'] = df['Gene'].astype(str)
        df['Gene name'] = df['Gene name'].astype(str)
        sub = df[(df['Gene'].str.upper()=='ENSG00000184634') | (df['Gene name'].str.upper()==gene.upper())].copy()
        if sub.empty:
            print('Gene not found in HPA (long format)')
            return
        sub = sub.rename(columns={'Cell type':'cell_type','nTPM':'expr'})
        sub['expr'] = pd.to_numeric(sub['expr'], errors='coerce')
        sub = sub[['cell_type','expr']].dropna()
        sub.sort_values('expr', ascending=False).to_csv(out / 'hpa_single_cell_MED12.tsv', sep='\t', index=False)
        top = sub.head(30)
        plt.figure(figsize=(8,6))
        plt.barh(top['cell_type'][::-1], top['expr'][::-1], color='#4C78A8')
        plt.xlabel('nTPM')
        plt.title(f'HPA single cell type expression: {gene}')
        plt.tight_layout()
        plt.savefig(out / 'hpa_med12_sc_type_bar.png', dpi=300)
        plt.close()
        print('HPA single-cell parsed (long) ->', out / 'hpa_single_cell_MED12.tsv')
    else:
        # Wide format fallback: gene row with many cell-type columns
        gene_col = 'Gene' if 'Gene' in df.columns else None
        ens_col = next((c for c in df.columns if 'ensembl' in str(c).lower()), None)
        mask_gene = df[gene_col].astype(str).str.upper() == gene.upper() if gene_col else pd.Series([False]*len(df))
        mask_ens = df[ens_col].astype(str).str.upper().str.contains('ENSG00000184634') if (ens_col and gene.upper()=='MED12') else pd.Series([False]*len(df))
        mask = mask_gene | mask_ens
        sub = df.loc[mask].copy()
        if sub.empty:
            print('Gene not found in HPA (wide format)')
            return
        idcols = [c for c in ['Gene','Ensembl'] if c in sub.columns]
        valcols = [c for c in sub.columns if c not in idcols]
        long = sub.melt(id_vars=idcols, value_vars=valcols, var_name='cell_type', value_name='expr')
        long = long[pd.to_numeric(long['expr'], errors='coerce').notna()].copy()
        long['expr'] = long['expr'].astype(float)
        long.sort_values('expr', ascending=False).to_csv(out / 'hpa_single_cell_MED12.tsv', sep='\t', index=False)
        top = long.sort_values('expr', ascending=False).head(30)
        plt.figure(figsize=(8,6))
        plt.barh(top['cell_type'][::-1], top['expr'][::-1], color='#4C78A8')
        plt.xlabel('Expression (HPA)')
        plt.title(f'HPA single cell type expression: {gene}')
        plt.tight_layout()
        plt.savefig(out / 'hpa_med12_sc_type_bar.png', dpi=300)
        plt.close()
        print('HPA single-cell parsed (wide) ->', out / 'hpa_single_cell_MED12.tsv')


if __name__ == '__main__':
    main()
