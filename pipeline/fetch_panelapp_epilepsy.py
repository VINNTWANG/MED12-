import json
from pathlib import Path
from urllib.request import urlopen, Request


BASE = "https://panelapp.genomicsengland.co.uk/api/v1"


def get_json(url):
    req = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urlopen(req) as resp:
        return json.loads(resp.read().decode('utf-8'))


def search_panels(keyword: str, max_pages=5):
    url = f"{BASE}/panels/?search={keyword}"
    results = []
    while url and max_pages>0:
        data = get_json(url)
        results.extend(data.get('results', []))
        url = data.get('next')
        max_pages -= 1
    return results


def fetch_panel(panel_id: int):
    url = f"{BASE}/panels/{panel_id}/"
    return get_json(url)


def main():
    out = Path(__file__).with_name('out')
    out.mkdir(parents=True, exist_ok=True)
    # Find epilepsy-related panels
    panels = search_panels('epilepsy')
    # Pick top relevant panels by number_of_genes
    panels_sorted = sorted(panels, key=lambda p: p.get('number_of_genes', 0), reverse=True)
    # Filter by name containing 'epilep' to avoid unrelated panels
    panels_filtered = [p for p in panels_sorted if 'name' in p and ('epilep' in str(p['name']).lower())]
    chosen = panels_filtered[:3] if panels_filtered else panels_sorted[:3]
    results = []
    for p in chosen:
        pid = p.get('id') or p.get('panelapp_id') or p.get('pk')
        if not pid:
            continue
        detail = fetch_panel(pid)
        genes = []
        for g in detail.get('genes', []):
            symbol = None
            gd = g.get('gene_data') or {}
            symbol = gd.get('gene_symbol') or gd.get('hgnc_symbol') or gd.get('symbol')
            confidence = g.get('confidence_level') or g.get('level_of_evidence') or ''
            if symbol:
                genes.append({'symbol': symbol, 'confidence': confidence})
        results.append({'panel_id': pid, 'name': detail.get('name'), 'genes': genes})

    # Write consolidated TSV with green genes per panel
    for entry in results:
        name = entry.get('name') or f"panel_{entry.get('panel_id')}"
        safe = ''.join(c if c.isalnum() else '_' for c in name)[:50]
        tsv = out / f"panelapp_{safe}.tsv"
        with tsv.open('w', encoding='utf-8') as f:
            f.write('symbol\tconfidence\n')
            for g in entry['genes']:
                f.write(f"{g['symbol']}\t{g['confidence']}\n")
        print('Panel genes ->', tsv)


if __name__ == '__main__':
    main()
