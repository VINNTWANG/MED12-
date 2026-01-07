import json
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from utils_config import load_config


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def load_am(tsv_path: str) -> pd.DataFrame:
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    cols = [c.strip() for c in header.split('\t')]
    df = pd.read_csv(tsv_path, sep='\t', comment='#', names=cols)
    df.columns = [c.strip().lstrip('# ').strip() for c in df.columns]
    return df


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base / Path(cfg['out_dir'])).resolve()
    ensure_out(out)

    base = Path(__file__).parent
    am_path = (base / Path(cfg['alpha_missense_file'])).resolve()
    df = load_am(str(am_path))
    d100 = df[df['position'] == 100].copy()
    if d100.empty:
        print('No AlphaMissense data for position 100 found.')
        return

    # Rank all substitutions at D100
    d100['aa_change'] = d100['a.a.1'].astype(str) + '100' + d100['a.a.2'].astype(str)
    d100 = d100.sort_values('pathogenicity score', ascending=False)
    d100.to_csv(out / 'd100_substitutions.tsv', sep='\t', index=False)

    # Focus on D100I if present
    d100i = d100[d100['a.a.2'] == 'I']
    summary = {
        'n_d100_variants': int(d100.shape[0]),
        'top3': d100[['aa_change', 'pathogenicity score']].head(3).to_dict(orient='records'),
        'd100i_present': bool(not d100i.empty),
        'd100i_score': float(d100i['pathogenicity score'].iloc[0]) if not d100i.empty else None,
        'd100i_class': str(d100i['pathogenicity class'].iloc[0]) if not d100i.empty else None,
    }
    with open(out / 'd100_focus_summary.json', 'w', encoding='utf-8') as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    # Bar plot for substitutions at D100
    plt.figure(figsize=(8, 4))
    colors = ['#D73027' if aa == 'I' else '#7570B3' for aa in d100['a.a.2']]
    plt.bar(d100['aa_change'], d100['pathogenicity score'], color=colors)
    plt.ylabel('AlphaMissense pathogenicity score')
    plt.xlabel('Substitution at D100')
    plt.title('D100 substitution spectrum (MED12)')
    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.savefig(out / 'd100_substitutions_bar.png', dpi=300)
    plt.close()

    print('D100 focus written to', out)


if __name__ == '__main__':
    main()
