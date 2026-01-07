import json
import re
from collections import Counter
from pathlib import Path


KEY_TERMS = [
    r'epilep', r'seizure', r'cortical dysplasia', r'focal cortical dysplasia', r'\bFCD\b',
    r'brain', r'cerebral', r'neurodevelopment', r'intellectual disab', r'developmental delay'
]


def load_pages(prefix: str, out_dir: Path):
    for p in sorted(out_dir.glob(f'{prefix}_page_*.json')):
        try:
            obj = json.loads(p.read_text(encoding='utf-8'))
            for h in obj.get('hits', []):
                yield h
        except Exception:
            continue


def extract_terms_from_clinvar(hit) -> list[str]:
    cv = hit.get('clinvar', {})
    terms = set()
    # top-level traits
    for k in ['trait', 'condition', 'disease_name']:
        v = cv.get(k)
        if isinstance(v, str):
            terms.add(v)
        elif isinstance(v, list):
            for it in v:
                if isinstance(it, str):
                    terms.add(it)
                elif isinstance(it, dict):
                    n = it.get('name') or it.get('trait')
                    if n: terms.add(str(n))
    # rcv list
    rcv = cv.get('rcv') or []
    if isinstance(rcv, list):
        for it in rcv:
            if not isinstance(it, dict):
                continue
            # common places for names
            for k in ['conditions', 'condition', 'trait', 'disease_name']:
                v = it.get(k)
                if isinstance(v, str):
                    terms.add(v)
                elif isinstance(v, list):
                    for el in v:
                        if isinstance(el, str): terms.add(el)
                        elif isinstance(el, dict):
                            n = el.get('name') or el.get('trait')
                            if n: terms.add(str(n))
    # strip and normalize
    cleaned = []
    for t in terms:
        t2 = re.sub(r'\s+', ' ', str(t)).strip()
        if t2: cleaned.append(t2)
    return cleaned


def main():
    base = Path(__file__).parent
    out_dir = (base / 'out').resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    # MED12
    hits = list(load_pages('myvariant_MED12_clinvar', out_dir))
    if not hits:
        print('No MED12 ClinVar pages found. Run fetch_family_myvariant_pages.ps1 first.')
        return
    all_terms = []
    rows = []
    for h in hits:
        terms = extract_terms_from_clinvar(h)
        all_terms.extend(terms)
        # clinical significance if available
        cv = h.get('clinvar', {})
        sig = cv.get('clinical_significance')
        if isinstance(sig, list): sig = ','.join(map(str, sig))
        rows.append({'variant_id': h.get('_id'), 'clinical_significance': sig, 'terms': '; '.join(terms)})

    # Frequency table
    cnt = Counter([t.lower() for t in all_terms])
    freq_rows = sorted(cnt.items(), key=lambda x: x[1], reverse=True)
    with (out_dir / 'clinvar_med12_disease_terms.tsv').open('w', encoding='utf-8') as f:
        f.write('term\tcount\n')
        for term, c in freq_rows:
            f.write(f'{term}\t{c}\n')

    # Epilepsy/FCD subset
    pat = re.compile('|'.join(KEY_TERMS), re.IGNORECASE)
    with (out_dir / 'clinvar_med12_epilepsy_fcd.tsv').open('w', encoding='utf-8') as f:
        f.write('variant_id\tclinical_significance\tterms\n')
        for r in rows:
            if pat.search(r['terms']):
                f.write(f"{r['variant_id']}\t{r['clinical_significance'] or ''}\t{r['terms']}\n")

    print('ClinVar disease term tables written to out/')


if __name__ == '__main__':
    main()

