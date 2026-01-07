import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen, Request


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def get_ensembl_gene_id(symbol: str) -> str:
    # MyGene.info
    url = 'https://mygene.info/v3/query?' + urlencode({'q': f'symbol:{symbol}', 'species': 'human', 'fields': 'ensembl.gene', 'size': 1})
    with urlopen(Request(url, headers={'User-Agent': 'Mozilla/5.0'})) as resp:
        data = json.loads(resp.read().decode('utf-8'))
    hits = data.get('hits', [])
    if not hits:
        return None
    ens = hits[0].get('ensembl')
    if isinstance(ens, list):
        return ens[0].get('gene')
    if isinstance(ens, dict):
        return ens.get('gene')
    return None


def fetch_gtex_expression(gencode_id: str):
    # GTEx v8 REST
    base = 'https://gtexportal.org/rest/v1/expression/geneExpression'
    url = base + '?' + urlencode({'gencodeId': gencode_id, 'format': 'json'})
    with urlopen(Request(url, headers={'User-Agent': 'Mozilla/5.0'})) as resp:
        data = json.loads(resp.read().decode('utf-8'))
    return data


def write_tsv(rows, keys, path: Path):
    with path.open('w', encoding='utf-8') as f:
        f.write('\t'.join(keys) + '\n')
        for r in rows:
            f.write('\t'.join([str(r.get(k, '')) for k in keys]) + '\n')


def main():
    cfg = load_config()
    out_dir = Path(cfg['out_dir'])
    ensure_out(out_dir)
    gene = cfg.get('gene', 'MED12')

    ensg = get_ensembl_gene_id(gene)
    if not ensg:
        print('Failed to resolve Ensembl gene id for', gene)
        return
    print('Ensembl gene id:', ensg)
    try:
        data = fetch_gtex_expression(ensg)
        arr = data.get('geneExpression', [])
        rows = []
        for it in arr:
            rows.append({'tissue': it.get('tissueSiteDetailId') or it.get('tissue'), 'tpm': it.get('median') or it.get('medianTranscriptExpression')})
        if rows:
            write_tsv(rows, ['tissue', 'tpm'], out_dir / 'gtex_med12_tpm.tsv')
            print('GTEx expression ->', out_dir / 'gtex_med12_tpm.tsv')
        else:
            print('GTEx API returned no rows')
    except Exception as e:
        print('GTEx fetch failed:', e)


if __name__ == '__main__':
    main()

