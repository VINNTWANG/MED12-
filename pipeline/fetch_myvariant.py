import json
import time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen, Request
import ssl


def _ssl_context():
    ctx = ssl.create_default_context()
    try:
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    except Exception:
        pass
    return ctx


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def myvariant_query(q, fields, size=1000, max_pages=20, delay=0.3):
    base = "https://myvariant.info/v1/query"
    fetched = 0
    total = None
    page = 0
    while True:
        params = {
            'q': q,
            'fields': ','.join(fields),
            'size': size,
            'from': fetched
        }
        url = base + '?' + urlencode(params)
        req = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urlopen(req, context=_ssl_context()) as resp:
            data = json.loads(resp.read().decode('utf-8'))
        if total is None:
            total = int(data.get('total', 0))
        hits = data.get('hits', [])
        if not hits:
            break
        for h in hits:
            yield h
        fetched += len(hits)
        page += 1
        if fetched >= total:
            break
        if page >= max_pages:
            break
        time.sleep(delay)


def extract_fields(hit):
    # Variant identifier
    vid = hit.get('_id') or hit.get('hg19', {}).get('variant_id') or hit.get('hg38', {}).get('variant_id')
    clin = hit.get('clinvar', {})
    dbn = hit.get('dbnsfp', {})
    gna = hit.get('gnomad', {})

    # HGVSp from dbNSFP if present
    hgvsp = None
    # dbNSFP structures vary; try common paths
    for k in ['hgvs_pro', 'hvgs_p', 'hgvsp', 'hg38', 'hg19']:
        v = dbn.get(k)
        if isinstance(v, str) and v.startswith('p.'):
            hgvsp = v
            break
        if isinstance(v, dict):
            # e.g., dbnsfp.hg38.hgvsp
            vp = v.get('hgvsp') or v.get('hgvs_pro')
            if isinstance(vp, str) and vp.startswith('p.'):
                hgvsp = vp
                break

    # Scores
    cadd = None
    revel = None
    sift = None
    polyphen = None
    # CADD
    cadd_ann = hit.get('cadd') or dbn.get('cadd')
    if isinstance(cadd_ann, dict):
        cadd = cadd_ann.get('phred') or cadd_ann.get('raw')
    # REVEL/SIFT/PolyPhen often under dbNSFP
    if isinstance(dbn, dict):
        revel = dbn.get('revel', dbn.get('revel_score'))
        # SIFT may be numeric or string pred
        sift = dbn.get('sift', dbn.get('sift_pred'))
        polyphen = dbn.get('polyphen2', dbn.get('polyphen2_pred'))
        if isinstance(polyphen, dict):
            polyphen = polyphen.get('pred') or polyphen.get('hdiv_pred') or polyphen.get('hvar_pred')

    # ClinVar significance
    clin_sig = None
    if isinstance(clin, dict):
        clin_sig = clin.get('clinical_significance') or clin.get('rcv', [{}])[0].get('clinical_significance')

    # gnomAD AF summary (take max across subfields if present)
    gnomad_af = None
    if isinstance(gna, dict):
        for key in ['af', 'af_max', 'af_popmax']:
            if key in gna and isinstance(gna.get(key), (int, float)):
                gnomad_af = max(gnomad_af or 0.0, float(gna.get(key)))

    return {
        'variant_id': vid,
        'HGVSp': hgvsp,
        'ClinVar_significance': clin_sig,
        'gnomAD_AF': gnomad_af,
        'CADD': cadd,
        'REVEL': revel,
        'SIFT': sift,
        'PolyPhen': polyphen,
    }


def main():
    cfg = load_config()
    out_dir = Path(cfg['out_dir'])
    ensure_out(out_dir)

    # Use a broad query to avoid schema drift on fielded queries, then filter by gene symbol downstream.
    q = cfg.get('gene', 'MED12')
    fields = ['clinvar', 'dbnsfp', 'gnomad']
    rows = []
    for hit in myvariant_query(q, fields=fields, size=1000, max_pages=20):
        # Filter to MED12 by checking common places for gene symbol
        symbols = set()
        clin = hit.get('clinvar', {})
        if isinstance(clin, dict):
            g = clin.get('gene')
            if isinstance(g, dict):
                s = g.get('symbol')
                if s: symbols.add(str(s).upper())
            elif isinstance(g, list):
                for it in g:
                    s = it.get('symbol') if isinstance(it, dict) else None
                    if s: symbols.add(str(s).upper())
        dbn = hit.get('dbnsfp', {})
        if isinstance(dbn, dict):
            g = dbn.get('gene') or {}
            if isinstance(g, dict):
                for k in ['symbol', 'gene_name', 'genename']:
                    s = g.get(k)
                    if s: symbols.add(str(s).upper())
        if 'MED12' not in symbols:
            continue
        row = extract_fields(hit)
        rows.append(row)

    # Write TSV
    if rows:
        # Simple writer
        keys = ['variant_id', 'HGVSp', 'ClinVar_significance', 'gnomAD_AF', 'CADD', 'REVEL', 'SIFT', 'PolyPhen']
        tsv_path = out_dir / 'myvariant_med12_variants.tsv'
        with tsv_path.open('w', encoding='utf-8') as f:
            f.write('\t'.join(keys) + '\n')
            for r in rows:
                f.write('\t'.join([str(r.get(k, '')) for k in keys]) + '\n')
        # D100 subset
        d100_path = out_dir / 'myvariant_d100.tsv'
        with d100_path.open('w', encoding='utf-8') as f:
            f.write('\t'.join(keys) + '\n')
            for r in rows:
                h = r.get('HGVSp') or ''
                if '100' in h:
                    f.write('\t'.join([str(r.get(k, '')) for k in keys]) + '\n')
        print('MyVariant outputs ->', tsv_path, 'and', d100_path)
    else:
        print('No variants returned from MyVariant.info')


if __name__ == '__main__':
    main()
