from pathlib import Path
import zipfile
import io
import pandas as pd
import matplotlib.pyplot as plt


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    zip_path = base/'data'/'brainspan'/'genes_matrix_csv.zip'
    if not zip_path.exists():
        print('Place BrainSpan genes_matrix_csv.zip under pipeline/data/brainspan/')
        return
    # Read CSV inside zip (genes_matrix.csv)
    with zipfile.ZipFile(zip_path, 'r') as zf:
        names = zf.namelist()
        # Try common filenames
        name = None
        candidates = [n for n in names if n.lower().endswith('.csv')]
        for n in candidates:
            ln = n.lower()
            if 'gene' in ln and 'matrix' in ln:
                name = n; break
        if name is None and candidates:
            # fallback: largest csv
            name = max(candidates, key=lambda n: zf.getinfo(n).file_size)
        if not name:
            print('No CSV found inside BrainSpan zip')
            return
        with zf.open(name) as f:
            data = f.read()
    df = pd.read_csv(io.BytesIO(data))
    # Detect gene columns heuristically
    candidates = [c for c in df.columns if 'symbol' in c.lower() or 'gene' in c.lower()]
    mask_any = pd.Series([False]*len(df))
    for c in candidates:
        ser = df[c].astype(str).str.upper()
        if 'SYMBOL' in c.upper():
            mask_any |= (ser=='MED12')
        # generic gene columns may hold Ensembl ids or symbols
        mask_any |= ser.str.contains('MED12') | ser.str.contains('ENSG00000184634')
    sub = df[mask_any]
    if sub.empty:
        print('MED12 not found in BrainSpan matrix; columns:', list(df.columns)[:10])
        return
    # Melt to long
    idcols = [c for c in ['gene_symbol','gene_id'] if c in df.columns]
    valcols = [c for c in df.columns if c not in idcols]
    long = sub.melt(id_vars=idcols, value_vars=valcols, var_name='sample', value_name='expr')
    long['expr'] = pd.to_numeric(long['expr'], errors='coerce')
    long = long.dropna(subset=['expr'])
    # Heuristic parse of sample to extract region and age if encoded (e.g., 'A1C_s16')
    long.to_csv(out/'brainspan_MED12_long.tsv', sep='\t', index=False)
    # Simple ranked bar of top 20 samples
    top = long.sort_values('expr', ascending=False).head(20)
    plt.figure(figsize=(10,4))
    plt.bar(top['sample'], top['expr'], color='#4C78A8')
    plt.xticks(rotation=90)
    plt.ylabel('Expression')
    plt.title('BrainSpan MED12: top samples')
    plt.tight_layout()
    p = out/'brainspan_MED12_top_samples.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('BrainSpan parsed ->', out/'brainspan_MED12_long.tsv')


if __name__ == '__main__':
    main()
