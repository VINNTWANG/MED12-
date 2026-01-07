import json
from pathlib import Path
from urllib.request import urlopen, Request


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def fetch_gnomad_constraint(gene_symbol: str) -> dict:
    url = "https://gnomad.broadinstitute.org/api"
    query = {
        'query': (
            'query($geneSymbol:String!){\n'
            '  gene(gene_symbol:$geneSymbol){\n'
            '    gene_id gene_symbol\n'
            '    gnomad_constraint{ pLI oe_lof oe_mis oe_syn lof_z mis_z loeuf }\n'
            '  }\n'
            '}'
        ),
        'variables': {'geneSymbol': gene_symbol}
    }
    req = Request(url, data=json.dumps(query).encode('utf-8'), headers={'Content-Type': 'application/json'})
    with urlopen(req) as resp:
        data = json.loads(resp.read().decode('utf-8'))
    return data


def main():
    cfg = load_config()
    out_dir = Path(cfg['out_dir'])
    ensure_out(out_dir)
    gene = cfg.get('gene', 'MED12')
    try:
        data = fetch_gnomad_constraint(gene)
        (out_dir / 'gnomad_constraint.json').write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding='utf-8')
        print('gnomAD constraint ->', out_dir / 'gnomad_constraint.json')
    except Exception as e:
        print('Failed to fetch gnomAD constraint:', e)


if __name__ == '__main__':
    main()

