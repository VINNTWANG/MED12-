import gzip
from pathlib import Path
import json
import matplotlib.pyplot as plt
import pandas as pd


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def ensembl_lookup_symbol(symbol: str):
    import json as _json
    from urllib.request import urlopen, Request
    url = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{symbol}?expand=1"
    req = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urlopen(req) as resp:
        return _json.loads(resp.read().decode('utf-8'))


def pick_canonical_translation(lookup_json):
    canonical_id = lookup_json.get('canonical_transcript') or lookup_json.get('canonical')
    transcripts = lookup_json.get('transcripts', [])
    chosen = None
    if canonical_id:
        for t in transcripts:
            if t.get('id') == canonical_id:
                chosen = t
                break
    if not chosen:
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
    import json as _json
    from urllib.request import urlopen, Request
    url = f"https://rest.ensembl.org/map/translation/{translation_id}/1..{length}?content-type=application/json"
    req = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urlopen(req) as resp:
        return _json.loads(resp.read().decode('utf-8'))


def build_aa_to_codon_map(map_json):
    aa2codon = {}
    for m in map_json.get('mappings', []):
        aa_start = int(m.get('start'))
        aa_end = int(m.get('end'))
        chrom = m.get('mapped', {}).get('seq_region_name') or m.get('seq_region_name')
        g_start = int(m.get('mapped', {}).get('start') or m.get('start'))
        g_end = int(m.get('mapped', {}).get('end') or m.get('end'))
        strand = int(m.get('mapped', {}).get('strand') or m.get('strand') or 1)
        n = aa_end - aa_start + 1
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
            aa2codon[pos] = (chrom, sorted(codon))
            pos += 1
    return aa2codon


def load_mtr_bed(path: Path):
    opener = gzip.open if path.suffix == '.gz' else open
    rows = []
    with opener(path, 'rt', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line.strip() or line.startswith('#'): continue
            parts = line.strip().split('\t')
            if len(parts) < 4: continue
            chrom, start, end, score = parts[0], int(parts[1]), int(parts[2]), parts[3]
            try:
                val = float(score)
            except Exception:
                val = None
            rows.append((chrom.replace('chr',''), start, end, val))
    return pd.DataFrame(rows, columns=['chrom','start','end','score'])


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    # MTR bed path
    mtr_path = base/'data'/'constraint'/'mtr.bed'
    if not mtr_path.exists() and (base/'data'/'constraint'/'mtr.bed.gz').exists():
        mtr_path = base/'data'/'constraint'/'mtr.bed.gz'
    if not mtr_path.exists():
        print('Missing MTR bed (mtr.bed or mtr.bed.gz) under pipeline/data/constraint')
        print('Place a BED with columns: chrom, start, end, score (MTR)')
        return
    # Mapping
    try:
        lk = ensembl_lookup_symbol(cfg.get('gene','MED12'))
        tr, prot_id = pick_canonical_translation(lk)
        plen = int(tr.get('translation', {}).get('length'))
        mp = ensembl_map_translation_to_genome(prot_id, plen)
        aa2codon = build_aa_to_codon_map(mp)
    except Exception as e:
        print('Ensembl mapping failed:', e)
        return
    mtr = load_mtr_bed(mtr_path)
    byc = {c: dfc[['start','end','score']].values.tolist() for c, dfc in mtr.groupby('chrom')}
    rows = []
    for pos, (chrom, bases) in aa2codon.items():
        ivals = byc.get(chrom, [])
        vals = []
        for b in bases:
            for s,e,sc in ivals:
                if s <= b < e:
                    if sc is not None:
                        vals.append(sc)
                    break
        mean_mtr = sum(vals)/len(vals) if vals else None
        rows.append({'position': pos, 'mtr_score': mean_mtr})
    df_out = pd.DataFrame(rows)
    df_out.to_csv(out/'mtr_by_residue.tsv', sep='\t', index=False)
    if df_out['mtr_score'].notna().any():
        plt.figure(figsize=(10,3))
        plt.plot(df_out['position'], df_out['mtr_score'], lw=1, color='#9467bd')
        plt.axvline(100, color='red', ls='--', lw=1)
        plt.xlabel('Residue position')
        plt.ylabel('MTR')
        plt.title('Missense Tolerance Ratio (MTR) across MED12')
        plt.tight_layout()
        p = out/'mtr_by_residue.png'
        plt.savefig(p, dpi=300)
        try:
            plt.savefig(p.with_suffix('.svg'))
            plt.savefig(p.with_suffix('.pdf'))
        except Exception:
            pass
        plt.close()
    print('MTR mapping ->', out/'mtr_by_residue.tsv')


if __name__ == '__main__':
    main()

