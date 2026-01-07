from pathlib import Path
import json
import pandas as pd


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def find_constraint_file(root: Path) -> Path | None:
    candidates = list((root/'data'/'gnomad').glob('gnomad.v*.lof_metrics.by_gene.txt.*'))
    if not candidates:
        candidates = list((root/'data'/'gnomad').glob('gnomad.v*.lof_metrics.by_transcript.txt.*'))
    return candidates[0] if candidates else None


def parse_constraint_table(path: Path, gene_symbol: str) -> dict | None:
    # bgzip (bgz) is gzip-compatible; pandas may not infer .bgz, so force gzip when needed
    comp = 'gzip' if path.suffix in ('.bgz', '.gz') else 'infer'
    df = pd.read_csv(path, sep='\t', compression=comp, low_memory=False)
    cols = {c.lower(): c for c in df.columns}
    # Identify gene or gene_name column
    gene_col = cols.get('gene') or cols.get('gene_name') or cols.get('gene_symbol')
    if not gene_col:
        # v3 by_transcript may have 'gene' as Ensembl; also check for 'gene_id' and a 'gene' symbol column
        gene_col = next((c for c in df.columns if 'gene' in c.lower()), None)
    # Filter rows for gene_symbol (case-insensitive)
    mask = df[gene_col].astype(str).str.upper() == gene_symbol.upper()
    sub = df.loc[mask].copy()
    if sub.empty:
        # try 'gene' might be Ensembl; check a 'gene' symbol column
        sym_col = None
        for k in ['gene_name', 'gene_symbol', 'symbol']:
            if cols.get(k):
                sym_col = cols[k]
                break
        if sym_col:
            mask2 = df[sym_col].astype(str).str.upper() == gene_symbol.upper()
            sub = df.loc[mask2].copy()
    if sub.empty:
        return None
    # Pick the row with most complete metrics
    row = sub.iloc[0]
    def pick(*names):
        for n in names:
            if n in df.columns:
                val = row[n]
                if pd.notna(val):
                    return float(val)
        return None
    result = {
        'gene': gene_symbol,
        'loeuf': pick('loeuf', 'oe_lof_upper'),
        'oe_lof': pick('oe_lof'),
        'oe_mis': pick('oe_mis'),
        'oe_syn': pick('oe_syn'),
        'lof_z': pick('lof_z'),
        'mis_z': pick('mis_z'),
        'syn_z': pick('syn_z'),
        'constraint_version': path.name,
    }
    return result


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    f = find_constraint_file(base)
    if not f:
        print('No gnomAD constraint file found under pipeline/data/gnomad/. Expected *lof_metrics.by_gene.txt.bgz or *by_transcript.txt.bgz')
        return
    res = parse_constraint_table(f, cfg.get('gene','MED12'))
    if not res:
        print('Gene not found in constraint table')
        return
    (out/'gnomad_constraint.json').write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding='utf-8')
    print('Parsed gnomAD constraint ->', out/'gnomad_constraint.json')


if __name__ == '__main__':
    main()
