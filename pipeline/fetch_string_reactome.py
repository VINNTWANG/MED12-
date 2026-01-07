import json
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen, Request


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def fetch_string_network(symbol: str, species=9606, required_score=400):
    base = 'https://string-db.org/api/json/network'
    params = {
        'identifiers': symbol,
        'species': species,
        'required_score': required_score,
    }
    url = base + '?' + urlencode(params)
    req = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urlopen(req) as resp:
        return json.loads(resp.read().decode('utf-8'))


def write_tsv(rows, keys, path: Path):
    with path.open('w', encoding='utf-8') as f:
        f.write('\t'.join(keys) + '\n')
        for r in rows:
            f.write('\t'.join([str(r.get(k, '')) for k in keys]) + '\n')


def reactome_enrich(genes):
    # Reactome AnalysisService identifiers/projection (POST gene list)
    # Docs: https://reactome.org/AnalysisService/
    url = 'https://reactome.org/AnalysisService/identifiers/projection'
    body = ('\n'.join(genes)).encode('utf-8')
    req = Request(url, data=body, headers={'Content-Type': 'text/plain'})
    with urlopen(req) as resp:
        data = json.loads(resp.read().decode('utf-8'))
    # Extract ranked pathways
    pathways = []
    for p in data.get('pathways', []):
        pathways.append({
            'Pathway': p.get('name'),
            'FDR': p.get('fdr'),
            'EntitiesFound': p.get('entities', {}).get('found'),
            'EntitiesRatio': p.get('entities', {}).get('ratio'),
            'stId': p.get('stId')
        })
    pathways.sort(key=lambda x: (x['FDR'] if x['FDR'] is not None else 1.0))
    return pathways


def main():
    cfg = load_config()
    out_dir = Path(cfg['out_dir'])
    ensure_out(out_dir)
    gene = cfg.get('gene', 'MED12')

    try:
        net = fetch_string_network(gene)
    except Exception as e:
        print('STRING fetch failed:', e)
        return

    rows = []
    genes = set([gene])
    for edge in net:
        a = edge.get('preferredName_A') or edge.get('protein1')
        b = edge.get('preferredName_B') or edge.get('protein2')
        score = edge.get('score') or edge.get('combined_score')
        rows.append({'A': a, 'B': b, 'score': score})
        if a: genes.add(str(a))
        if b: genes.add(str(b))
    rows.sort(key=lambda r: r.get('score') or 0, reverse=True)
    write_tsv(rows, ['A', 'B', 'score'], out_dir / 'string_med12_network.tsv')
    print('STRING network ->', out_dir / 'string_med12_network.tsv')

    # Reactome enrichment using STRING neighborhood
    try:
        pathways = reactome_enrich(sorted(list(genes)))
        write_tsv(pathways, ['Pathway', 'FDR', 'EntitiesFound', 'EntitiesRatio', 'stId'], out_dir / 'reactome_from_string.tsv')
        print('Reactome enrichment ->', out_dir / 'reactome_from_string.tsv')
    except Exception as e:
        print('Reactome enrichment failed:', e)


if __name__ == '__main__':
    main()

