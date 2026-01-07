import gzip
from pathlib import Path
import json
import time
import urllib.error
from urllib.request import urlopen, Request
import matplotlib.pyplot as plt
import pandas as pd


def load_config():
    from utils_config import load_config as _load
    return _load()


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def _get_json_retry(url: str, retries: int = 10, backoff: float = 1.5):
    last = None
    for i in range(retries):
        try:
            req = Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            with urlopen(req, timeout=20) as resp:
                data = resp.read().decode('utf-8')
                if data and data.strip().startswith('{'):
                    return json.loads(data)
        except Exception as e:
            last = e
        time.sleep(backoff * (i+1))
    if last:
        raise last
    raise RuntimeError('Failed to fetch JSON')


def ensembl_lookup_symbol(symbol: str, use_grch37=False):
    host = 'https://grch37.rest.ensembl.org' if use_grch37 else 'https://rest.ensembl.org'
    url = f"{host}/lookup/symbol/homo_sapiens/{symbol}?expand=1"
    return _get_json_retry(url)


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


def ensembl_map_translation_to_genome(translation_id: str, length: int, use_grch37=False):
    host = 'https://grch37.rest.ensembl.org' if use_grch37 else 'https://rest.ensembl.org'
    url = f"{host}/map/translation/{translation_id}/1..{length}?content-type=application/json"
    return _get_json_retry(url)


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


def load_ccr_bed(path: Path):
    # Expect columns: chrom, start, end, score
    import io
    rows = []
    opener = gzip.open if path.suffix == '.gz' else open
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
    df = pd.DataFrame(rows, columns=['chrom','start','end','score'])
    return df


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    # Required local CCR bed
    ccr_path = base/'data'/'constraint'/'ccr.bed'
    if not ccr_path.exists() and (base/'data'/'constraint'/'ccr.bed.gz').exists():
        ccr_path = base/'data'/'constraint'/'ccr.bed.gz'
    if not ccr_path.exists():
        print('Missing CCR bed (ccr.bed or ccr.bed.gz) under pipeline/data/constraint')
        print('Place a BED with columns: chrom, start, end, score')
        return
    # Ensembl mapping
    gene = cfg.get('gene','MED12')
    # Prefer GRCh37 first (CCR v2 is GRCh37)
    try:
        lk = ensembl_lookup_symbol(gene, use_grch37=True)
        tr, prot_id = pick_canonical_translation(lk)
        plen = int(tr.get('translation', {}).get('length'))
        mp = ensembl_map_translation_to_genome(prot_id, plen, use_grch37=True)
        aa2codon = build_aa_to_codon_map(mp)
    except Exception:
        try:
            lk = ensembl_lookup_symbol(gene, use_grch37=False)
            tr, prot_id = pick_canonical_translation(lk)
            plen = int(tr.get('translation', {}).get('length'))
            mp = ensembl_map_translation_to_genome(prot_id, plen, use_grch37=False)
            aa2codon = build_aa_to_codon_map(mp)
        except Exception as e2:
            print('Ensembl mapping failed (both GRCh37 and GRCh38):', e2)
            return
    ccr = load_ccr_bed(ccr_path)
    # Build per-residue CCR: mean score across codon bases overlapping CCR intervals
    # For efficiency, index CCR by chrom
    byc = {c: dfc[['start','end','score']].values.tolist() for c, dfc in ccr.groupby('chrom')}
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
        mean_ccr = sum(vals)/len(vals) if vals else None
        rows.append({'position': pos, 'ccr_score': mean_ccr})
    df_out = pd.DataFrame(rows)
    df_out.to_csv(out/'ccr_by_residue.tsv', sep='\t', index=False)
    # Plot line where available
    if df_out['ccr_score'].notna().any():
        plt.figure(figsize=(10,3))
        plt.plot(df_out['position'], df_out['ccr_score'], lw=1, color='#2ca02c')
        plt.axvline(100, color='red', ls='--', lw=1)
        plt.xlabel('Residue position')
        plt.ylabel('CCR score')
        plt.title('Constrained Coding Regions (CCR) across MED12')
        plt.tight_layout()
        p = out/'ccr_by_residue.png'
        plt.savefig(p, dpi=300)
        try:
            plt.savefig(p.with_suffix('.svg'))
            plt.savefig(p.with_suffix('.pdf'))
        except Exception:
            pass
        plt.close()
    print('CCR mapping ->', out/'ccr_by_residue.tsv')


if __name__ == '__main__':
    main()
