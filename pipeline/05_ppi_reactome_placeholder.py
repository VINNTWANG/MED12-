"""
Offline-friendly placeholder for PPI and pathway enrichment integration.
Expect local TSV files under ./data as configured in config.yaml.

Accepted formats:
- STRING interactions (columns: preferredName_A, preferredName_B, score)
- Reactome enrichment (columns: Pathway, FDR, Genes)
"""
from pathlib import Path
import pandas as pd
from utils_config import load_config


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def main():
    cfg = load_config()
    out = Path(cfg['out_dir'])
    ensure_out(out)

    ext = cfg.get('external', {})
    string_path = Path(ext.get('string_interactions', ''))
    reactome_path = Path(ext.get('reactome_enrichment', ''))

    if string_path and string_path.exists():
        s = pd.read_csv(string_path, sep='\t|,', engine='python')
        # Normalize
        cols = {c.lower(): c for c in s.columns}
        a = cols.get('preferredname_a') or cols.get('protein1')
        b = cols.get('preferredname_b') or cols.get('protein2')
        score = cols.get('score') or cols.get('combined_score')
        s2 = s[[a, b, score]].copy()
        s2.columns = ['A', 'B', 'score']
        # Focus MED12 neighborhood
        med12_neighbors = s2[(s2['A'].str.upper() == 'MED12') | (s2['B'].str.upper() == 'MED12')]
        med12_neighbors = med12_neighbors.sort_values('score', ascending=False)
        med12_neighbors.to_csv(out / 'string_med12_neighbors.tsv', sep='\t', index=False)
        print('STRING neighbors ->', out / 'string_med12_neighbors.tsv')
    else:
        print('STRING file not found, skip.')

    if reactome_path and reactome_path.exists():
        r = pd.read_csv(reactome_path, sep='\t|,', engine='python')
        cols = {c.lower(): c for c in r.columns}
        pathway = cols.get('pathway') or list(r.columns)[0]
        fdr = cols.get('fdr') or cols.get('adj_p') or cols.get('p.adjust') or list(r.columns)[1]
        genes = cols.get('genes') or cols.get('gene_set') or list(r.columns)[-1]
        r2 = r[[pathway, fdr, genes]].copy()
        r2.columns = ['Pathway', 'FDR', 'Genes']
        r2 = r2.sort_values('FDR')
        r2.to_csv(out / 'reactome_ranked.tsv', sep='\t', index=False)
        print('Reactome enrichment ->', out / 'reactome_ranked.tsv')
    else:
        print('Reactome enrichment file not found, skip.')


if __name__ == '__main__':
    main()
