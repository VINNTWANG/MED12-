import json
import re
from pathlib import Path


AM_HEADER = ['Uniprot ACC','Entry name','Gene name','Ensemble id','protein variant','is_snv','a.a.1','position','a.a.2','pathogenicity score','pathogenicity class']


def parse_family_yaml(path: Path):
    entries = []
    cur = {}
    for raw in path.read_text(encoding='utf-8').splitlines():
        s = raw.strip()
        if not s or s.startswith('#'): continue
        if s.startswith('family:'): continue
        if s.startswith('- '):
            if cur: entries.append(cur); cur = {}
            rest = s[2:].strip()
            if rest and ':' in rest:
                k,v = rest.split(':',1)
                cur[k.strip()] = v.strip().strip('\"\'')
            continue
        if ':' in s:
            k,v = s.split(':',1)
            cur[k.strip()] = v.strip().strip('\"\'')
    if cur: entries.append(cur)
    return entries


def ensure_dirs():
    base = Path(__file__).parent
    (base/'data'/'alphamissense').mkdir(parents=True, exist_ok=True)
    (base/'out').mkdir(parents=True, exist_ok=True)


def load_uniprot_meta(acc: str, out_dir: Path):
    p = out_dir / f'uniprot_{acc}.json'
    if not p.exists():
        return None, None
    try:
        obj = json.loads(p.read_text(encoding='utf-8'))
        entry = obj.get('uniProtkbId')
        length = obj.get('sequence',{}).get('length')
        return entry, int(length) if length else None
    except Exception:
        return None, None


def parse_hits_to_rows(hits, gene: str, acc: str, entry_name: str, max_len: int|None):
    def class_from_score(s):
        if s is None: return ''
        if s >= 0.7: return 'likely_pathogenic'
        if s <= 0.3: return 'likely_benign'
        return 'ambiguous'
    seen = {}
    for h in hits:
        dbn = h.get('dbnsfp', {})
        # Extract HGVSp list
        hgvsp = dbn.get('hgvsp')
        if isinstance(hgvsp, str):
            hgvsp = [hgvsp]
        if not isinstance(hgvsp, list):
            continue
        # Scores
        am = dbn.get('alphamissense', {})
        score = None
        if isinstance(am, dict):
            sc = am.get('score')
            if isinstance(sc, list) and sc:
                # take max across isoforms
                score = max([x for x in sc if isinstance(x,(int,float))] or [None])
            elif isinstance(sc, (int,float)):
                score = float(sc)
        # Parse each HGVSp string
        for hv in hgvsp:
            if not isinstance(hv, str) or not hv.startswith('p.'):
                continue
            m = re.match(r'p\.[A-Za-z]{1,3}(\d+)[A-Za-z\*]{1,3}', hv)
            if not m:
                continue
            pos = int(m.group(1))
            if max_len and pos > max_len:
                continue
            # extract aa1 and aa2 if possible
            m2 = re.match(r'p\.([A-Za-z]{1,3})(\d+)([A-Za-z\*]{1,3})', hv)
            aa1, aa2 = '', ''
            if m2:
                aa1 = m2.group(1)
                aa2 = m2.group(3)
                # Convert three-letter to one-letter if needed
                aa_map = {'Ala':'A','Val':'V','Ile':'I','Leu':'L','Met':'M','Phe':'F','Tyr':'Y','Trp':'W','Gly':'G','Cys':'C','Ser':'S','Thr':'T','Asn':'N','Gln':'Q','Asp':'D','Glu':'E','Lys':'K','Arg':'R','His':'H','Pro':'P','Ter':'*'}
                aa1 = aa_map.get(aa1, aa1[0] if aa1 else '')
                aa2 = aa_map.get(aa2, aa2[0] if aa2 else '')
            key = (pos, aa2)
            if key in seen:
                # keep max score
                if score is not None and (seen[key][-2] is None or score > seen[key][-2]):
                    seen[key] = [acc, entry_name or '', gene, '', hv, 'True', aa1, pos, aa2, score, class_from_score(score)]
                continue
            seen[key] = [acc, entry_name or '', gene, '', hv, 'True', aa1, pos, aa2, score, class_from_score(score)]
    # Build rows
    rows = []
    for v in seen.values():
        # Fill None with ''
        rows.append([('' if x is None else x) for x in v])
    # Sort by position
    rows.sort(key=lambda r: (int(r[7]) if str(r[7]).isdigit() else 0, str(r[8])))
    return rows


def write_tsv(path: Path, rows):
    with path.open('w', encoding='utf-8') as f:
        f.write('# ' + '\t'.join(AM_HEADER)+'\n')
        for r in rows:
            f.write('\t'.join(map(str,r))+'\n')


def main():
    base = Path(__file__).parent
    ensure_dirs()
    fam = parse_family_yaml(base/'family.yaml')
    print('Family entries:', fam)
    out_dir = base/'out'
    for e in fam:
        gene = e.get('gene'); acc = e.get('uniprot'); relpath = e.get('path')
        print('Processing', gene, acc, relpath)
        if not gene or not acc or not relpath:
            continue
        entry_name, length = load_uniprot_meta(acc, out_dir)
        print('Uniprot', acc, 'entry', entry_name, 'len', length)
        # Read hits from MyVariant pages for this gene
        pages = sorted(out_dir.glob(f'myvariant_{gene}_dbnsfp_page_*.json'))
        if not pages:
            print('No MyVariant pages for', gene, '- run fetch_family_myvariant_pages.ps1')
            continue
        hits = []
        for p in pages:
            try:
                obj = json.loads(p.read_text(encoding='utf-8'))
                hits.extend(obj.get('hits', []))
            except Exception:
                continue
        print('Hits:', len(hits))
        rows = parse_hits_to_rows(hits, gene, acc, entry_name, length)
        if not rows:
            print('No parsed rows for', gene)
            continue
        out_tsv = (base/Path(relpath)).resolve()
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        write_tsv(out_tsv, rows)
        print('Wrote AlphaMissense-like TSV ->', out_tsv)


if __name__ == '__main__':
    main()
