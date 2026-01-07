from pathlib import Path
import json
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import hypergeom


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    string_tsv = out/'string_med12_network.tsv'
    if not string_tsv.exists():
        print('STRING network TSV not found')
        return
    df = pd.read_csv(string_tsv, sep='\t')
    neighbors = set(df.loc[df['A'].str.upper()=='MED12','B'].str.upper()) | set(df.loc[df['B'].str.upper()=='MED12','A'].str.upper())
    neighbors.discard('MED12')
    nodes = neighbors | {'MED12'}
    pfiles = sorted(out.glob('panelapp_*epilep*.tsv'))
    if not pfiles:
        pfiles = list(out.glob('panelapp_*.tsv'))
    panel_genes = set()
    for p in pfiles:
        try:
            pdf = pd.read_csv(p, sep='\t')
            if 'symbol' in pdf.columns:
                panel_genes |= set(pdf['symbol'].astype(str).str.upper())
        except Exception:
            continue
    universe = set(df['A'].astype(str).str.upper()) | set(df['B'].astype(str).str.upper())
    M = len(universe)
    K = len(universe & panel_genes)
    N = len(neighbors)
    k = len(neighbors & panel_genes)
    pval = float(hypergeom.sf(k-1, M, K, N)) if M>0 and K>0 else 1.0
    res = {'M':M, 'K':K, 'N':N, 'k':k, 'p_value':pval, 'panel_genes_in_neighbors': sorted(list(neighbors & panel_genes))}
    (out/'string_panel_enrichment.json').write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding='utf-8')
    exp = N * (K/M) if M>0 else 0
    plt.figure(figsize=(4,3))
    plt.bar(['Observed','Expected'], [k, exp], color=['#D62728','#9ecae1'])
    plt.ylabel('Count of epilepsy panel genes')
    plt.title(f'Enrichment in MED12 neighbors (p={pval:.2e})')
    plt.tight_layout()
    p = out/'string_panel_enrichment.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('Panel enrichment ->', p)


if __name__ == '__main__':
    main()

