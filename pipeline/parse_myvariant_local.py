import json
import re
from pathlib import Path


OUT_COLS = [
    'variant_id', 'HGVSp', 'ClinVar_significance', 'gnomAD_AF',
    'CADD_phred', 'REVEL', 'SIFT_pred', 'SIFT_score', 'PolyPhen_pred', 'PolyPhen_score',
    'phyloP_100way', 'phastCons_100way'
]


def read_pages(prefix: str, out_dir: Path):
    files = sorted(out_dir.glob(f'{prefix}_page_*.json'))
    for fp in files:
        data = json.loads(fp.read_text(encoding='utf-8'))
        for h in data.get('hits', []):
            yield h


def first_list(v):
    if isinstance(v, list) and v:
        return v[0]
    return v


def extract_row(hit):
    vid = hit.get('_id')
    clin = hit.get('clinvar') or {}
    dbn = hit.get('dbnsfp') or {}
    gna = hit.get('gnomad') or {}

    # HGVSp from dbNSFP
    hgvsp = dbn.get('hgvsp')
    if isinstance(hgvsp, list) and hgvsp:
        hgvsp = hgvsp[0]
    elif isinstance(hgvsp, str):
        pass
    else:
        # try snpeff.hgvs_p
        snpeff = hit.get('snpeff', {})
        ann = snpeff.get('ann', {})
        hgvsp = ann.get('hgvs_p')

    # ClinVar significance
    clin_sig = None
    if isinstance(clin, dict):
        clin_sig = clin.get('clinical_significance')
        if isinstance(clin_sig, list):
            clin_sig = ','.join(map(str, clin_sig))

    # gnomAD AF (heuristic)
    gnomad_af = None
    if isinstance(gna, dict):
        for key in ['af', 'af_max', 'af_popmax']:
            val = gna.get(key)
            if isinstance(val, (int, float)):
                gnomad_af = max(gnomad_af or 0.0, float(val))

    # CADD
    cadd_dict = hit.get('cadd') or dbn.get('cadd') or {}
    cadd_phred = cadd_dict.get('phred') if isinstance(cadd_dict, dict) else None

    # REVEL
    revel = dbn.get('revel')
    if isinstance(revel, dict):
        rv = revel.get('score')
        if isinstance(rv, list):
            rv = rv[0]
    else:
        rv = None

    # SIFT
    sift = dbn.get('sift') or dbn.get('sift4g')
    sift_pred = None
    sift_score = None
    if isinstance(sift, dict):
        sp = sift.get('pred')
        if isinstance(sp, list):
            sift_pred = sp[0]
        elif isinstance(sp, str):
            sift_pred = sp
        sc = sift.get('score')
        if isinstance(sc, list):
            sift_score = sc[0]
        elif isinstance(sc, (int, float)):
            sift_score = sc

    # PolyPhen2
    pp2 = dbn.get('polyphen2') or hit.get('polyphen')
    poly_pred = None
    poly_score = None
    if isinstance(pp2, dict):
        if 'hvar' in pp2 and isinstance(pp2['hvar'], dict):
            pv = pp2['hvar'].get('score')
            if isinstance(pv, list):
                poly_score = pv[0]
            elif isinstance(pv, (int, float)):
                poly_score = pv
            poly_pred = first_list(pp2['hvar'].get('pred'))
        else:
            # fallback
            poly_pred = first_list(pp2.get('pred'))
            poly_score = pp2.get('val')

    # Conservation from dbNSFP
    phy = dbn.get('phylop', {})
    phy_score = None
    if isinstance(phy, dict):
        s = None
        for k in ['100way_vertebrate', '470way_mammalian']:
            kv = phy.get(k)
            if isinstance(kv, dict) and 'score' in kv:
                s = kv['score']
                break
        if isinstance(s, list):
            phy_score = s[0]
        elif isinstance(s, (int, float)):
            phy_score = s

    pha = dbn.get('phastcons', {})
    pha_score = None
    if isinstance(pha, dict):
        s = None
        for k in ['100way_vertebrate', '470way_mammalian']:
            kv = pha.get(k)
            if isinstance(kv, dict) and 'score' in kv:
                s = kv['score']
                break
        if isinstance(s, list):
            pha_score = s[0]
        elif isinstance(s, (int, float)):
            pha_score = s

    return {
        'variant_id': vid,
        'HGVSp': hgvsp,
        'ClinVar_significance': clin_sig,
        'gnomAD_AF': gnomad_af,
        'CADD_phred': cadd_phred,
        'REVEL': rv,
        'SIFT_pred': sift_pred,
        'SIFT_score': sift_score,
        'PolyPhen_pred': poly_pred,
        'PolyPhen_score': poly_score,
        'phyloP_100way': phy_score,
        'phastCons_100way': pha_score,
    }


def write_tsv(rows, path: Path):
    with path.open('w', encoding='utf-8') as f:
        f.write('\t'.join(OUT_COLS) + '\n')
        for r in rows:
            f.write('\t'.join([str(r.get(k, '') if r.get(k, '') is not None else '') for k in OUT_COLS]) + '\n')


def main():
    out_dir = Path(__file__).with_name('out')
    rows = []
    for h in read_pages('myvariant_dbnsfp', out_dir):
        try:
            rows.append(extract_row(h))
        except Exception:
            continue
    for h in read_pages('myvariant_clinvar', out_dir):
        try:
            rows.append(extract_row(h))
        except Exception:
            continue
    if not rows:
        print('No local MyVariant pages found.')
        return
    tsv_path = out_dir / 'myvariant_med12_variants.tsv'
    write_tsv(rows, tsv_path)
    # D100 subset
    d100 = [r for r in rows if isinstance(r.get('HGVSp'), str) and re.search(r'p\.[A-Za-z]{1,3}100', r['HGVSp'])]
    write_tsv(d100, out_dir / 'myvariant_d100.tsv')
    print('Parsed MyVariant local pages ->', tsv_path)


if __name__ == '__main__':
    main()

