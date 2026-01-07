import json
from collections import defaultdict
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen, Request


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def get_json(url):
    req = Request(url, headers={'User-Agent': 'Mozilla/5.0', 'Content-Type': 'application/json'})
    with urlopen(req) as resp:
        return json.loads(resp.read().decode('utf-8'))


def ensembl_lookup_symbol(symbol: str):
    url = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{symbol}?expand=1"
    return get_json(url)


def pick_canonical_translation(lookup_json):
    # Try explicit canonical_transcript id
    canonical_id = lookup_json.get('canonical_transcript') or lookup_json.get('canonical')
    transcripts = lookup_json.get('transcripts', [])
    chosen = None
    if canonical_id:
        for t in transcripts:
            if t.get('id') == canonical_id:
                chosen = t
                break
    if not chosen:
        # fallback: first transcript with translation
        for t in transcripts:
            if t.get('translation'):
                chosen = t
                break
    if not chosen and transcripts:
        chosen = transcripts[0]
    if not chosen:
        return None, None
    tr = chosen
    protein_id = tr.get('translation', {}).get('id')
    return tr, protein_id


def ensembl_map_translation_to_genome(translation_id: str, length: int):
    url = f"https://rest.ensembl.org/map/translation/{translation_id}/1..{length}?content-type=application/json"
    return get_json(url)


def build_aa_to_codon_map(map_json):
    aa2codon = {}
    for m in map_json.get('mappings', []):
        aa_start = int(m.get('start'))
        aa_end = int(m.get('end'))
        chrom = m.get('mapped', {}).get('seq_region_name') or m.get('seq_region_name')
        g_start = int(m.get('mapped', {}).get('start') or m.get('start'))
        g_end = int(m.get('mapped', {}).get('end') or m.get('end'))
        strand = int(m.get('mapped', {}).get('strand') or m.get('strand') or 1)
        # Number of residues in this block
        n = aa_end - aa_start + 1
        # Genomic span length
        span = abs(g_end - g_start) + 1
        # Expect span == n*3
        step = 3 if strand >= 0 else -3
        # Determine first codon start based on strand
        if strand >= 0:
            c0 = g_start
        else:
            c0 = g_end
        pos = aa_start
        for i in range(n):
            if strand >= 0:
                codon = [c0 + 3*i + j for j in range(3)]
            else:
                codon = [c0 - 3*i - j for j in range(3)]
            aa2codon[pos] = (chrom, sorted(codon), strand)
            pos += 1
    return aa2codon


def ucsc_fetch_track(genome: str, track: str, chrom: str, start: int, end: int):
    base = 'https://api.genome.ucsc.edu/getData/track'
    params = {
        'genome': genome,
        'track': track,
        'chrom': f'chr{chrom}',
        'start': start,
        'end': end,
    }
    url = base + '?' + urlencode(params)
    req = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urlopen(req) as resp:
        data = json.loads(resp.read().decode('utf-8'))
    return data


def collect_scores_for_ranges(ranges, track):
    # ranges: list of (chrom, start, end)
    scores = defaultdict(dict)  # scores[chrom][pos] = value
    for chrom, start, end in ranges:
        try:
            d = ucsc_fetch_track('hg38', track, chrom, start, end)
        except Exception:
            continue
        # The response structure may include the track name as key
        arr = None
        for k, v in d.items():
            if isinstance(v, list):
                arr = v
                break
        if not arr:
            continue
        for it in arr:
            s = int(it.get('start'))
            e = int(it.get('end'))
            val = it.get('value') or it.get('score')
            if val is None:
                continue
            try:
                val = float(val)
            except Exception:
                continue
            for pos in range(s, e):
                scores[chrom][pos] = val
    return scores


def main():
    cfg = load_config()
    out_dir = Path(cfg['out_dir'])
    ensure_out(out_dir)
    gene = cfg.get('gene', 'MED12')

    # 1) Lookup & pick canonical translation
    lk = ensembl_lookup_symbol(gene)
    tr, prot_id = pick_canonical_translation(lk)
    if not tr or not prot_id:
        print('Failed to resolve canonical translation for', gene)
        return
    prot_len = int(tr.get('translation', {}).get('length') or tr.get('Translation', {}).get('length') or 0)
    if prot_len <= 0:
        print('Invalid protein length')
        return
    # 2) Map protein to genome
    mp = ensembl_map_translation_to_genome(prot_id, prot_len)
    aa2codon = build_aa_to_codon_map(mp)

    # 3) Prepare ranges per chromosome
    chrom_ranges = defaultdict(lambda: [10**18, -1])
    chrom_list = set()
    for _, (chrom, codon, _) in aa2codon.items():
        chrom_list.add(chrom)
        mn = min(codon)
        mx = max(codon)
        chrom_ranges[chrom][0] = min(chrom_ranges[chrom][0], mn)
        chrom_ranges[chrom][1] = max(chrom_ranges[chrom][1], mx)
    ranges = [(chrom, chrom_ranges[chrom][0], chrom_ranges[chrom][1]) for chrom in chrom_list]

    # 4) Fetch phyloP and phastCons
    phylo_scores = collect_scores_for_ranges(ranges, 'phyloP100way')
    phast_scores = collect_scores_for_ranges(ranges, 'phastCons100way')

    # 5) Aggregate per residue
    rows = []
    for pos in sorted(aa2codon.keys()):
        chrom, codon, strand = aa2codon[pos]
        phy = []
        pha = []
        for b in codon:
            if b in phylo_scores.get(chrom, {}):
                phy.append(phylo_scores[chrom][b])
            if b in phast_scores.get(chrom, {}):
                pha.append(phast_scores[chrom][b])
        row = {
            'position': pos,
            'chrom': chrom,
            'strand': strand,
            'codon_bases': ','.join(map(str, codon)),
            'phyloP_mean': sum(phy)/len(phy) if phy else None,
            'phastCons_mean': sum(pha)/len(pha) if pha else None,
            'missing_bases': 3 - len(phy),
        }
        rows.append(row)

    # Write TSV
    out_tsv = out_dir / 'conservation_by_residue.tsv'
    with out_tsv.open('w', encoding='utf-8') as f:
        keys = ['position', 'chrom', 'strand', 'codon_bases', 'phyloP_mean', 'phastCons_mean', 'missing_bases']
        f.write('\t'.join(keys) + '\n')
        for r in rows:
            f.write('\t'.join([str(r.get(k, '')) for k in keys]) + '\n')
    print('Conservation per-residue ->', out_tsv)

    # D100 summary
    d100 = next((r for r in rows if r['position'] == 100), None)
    if d100:
        (out_dir / 'd100_conservation.json').write_text(json.dumps(d100, ensure_ascii=False, indent=2), encoding='utf-8')
        print('D100 conservation ->', out_dir / 'd100_conservation.json')


if __name__ == '__main__':
    main()

