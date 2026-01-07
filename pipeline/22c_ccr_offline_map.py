from pathlib import Path
import gzip
import re
import json
import matplotlib.pyplot as plt
import pandas as pd


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def parse_gtf_cds(gtf_path: Path, gene_symbol='MED12', preferred_transcript='ENST00000374080'):
    opener = gzip.open if gtf_path.suffix == '.gz' else open
    cds = []
    with opener(gtf_path, 'rt', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            chrom, source, feature, start, end, score, strand, frame, attrs = parts[:9]
            if feature != 'CDS':
                continue
            # parse attributes
            d = {}
            for m in re.finditer(r'(\S+)\s+"([^"]+)";?', attrs):
                d[m.group(1)] = m.group(2)
            gname = d.get('gene_name') or d.get('gene') or d.get('gene_symbol')
            tid = d.get('transcript_id')
            if not gname or gname.upper() != gene_symbol.upper():
                continue
            cds.append({
                'chrom': chrom.replace('chr',''),
                'start': int(start),
                'end': int(end),
                'strand': strand,
                'phase': int(frame) if frame in ('0','1','2') else 0,
                'transcript_id': tid or ''
            })
    if not cds:
        return []
    df = pd.DataFrame(cds)
    # pick transcript
    tids = sorted(df['transcript_id'].unique().tolist())
    if preferred_transcript in tids:
        tsel = preferred_transcript
    else:
        # choose transcript with max CDS length
        lens = df.groupby('transcript_id').apply(lambda x: int((x['end']-x['start']+1).sum())).sort_values(ascending=False)
        tsel = lens.index[0]
    dft = df[df['transcript_id']==tsel].copy()
    # order by transcript direction
    strand = dft['strand'].iloc[0]
    if strand == '+':
        dft = dft.sort_values('start')
    else:
        dft = dft.sort_values('start', ascending=False)
    return dft.to_dict(orient='records')


def build_residue_to_bases(cds_list):
    if not cds_list:
        return {}
    strand = cds_list[0]['strand']
    residue_map = {}  # pos -> list[(chrom, base0)] base0 = 0-based genomic position
    protein_pos = 1
    codon_count = 0
    for seg in cds_list:
        chrom = seg['chrom']
        start = seg['start']
        end = seg['end']
        phase = seg['phase']
        # reset codon_count at segment boundary based on phase
        if phase in (0,1,2):
            codon_count = phase
        if strand == '+':
            positions = range(start, end+1)
        else:
            positions = range(end, start-1, -1)
        for gp in positions:
            residue_map.setdefault(protein_pos, []).append((chrom, gp-1))  # 0-based for BED
            codon_count += 1
            if codon_count == 3:
                protein_pos += 1
                codon_count = 0
    return residue_map


def load_ccr_bed(path: Path):
    opener = gzip.open if path.suffix == '.gz' else open
    rows = []
    with opener(path, 'rt', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 4:
                continue
            chrom, start, end, ccr_pct = parts[0], int(parts[1]), int(parts[2]), parts[3]
            try:
                val = float(ccr_pct)
            except Exception:
                continue
            rows.append((chrom.replace('chr',''), start, end, val))
    df = pd.DataFrame(rows, columns=['chrom','start','end','ccr_pct'])
    return df


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    gtf = base/'data'/'constraint'/'gencode.v19.annotation.gtf.gz'
    ccr = base/'data'/'constraint'/'ccr.bed.gz'
    if not gtf.exists():
        print('GTF not found:', gtf)
        return
    if not ccr.exists():
        ccr = base/'data'/'constraint'/'ccr.bed'
        if not ccr.exists():
            print('CCR BED not found under pipeline/data/constraint')
            return
    cds_list = parse_gtf_cds(gtf)
    if not cds_list:
        print('No CDS parsed for MED12 in GTF')
        return
    residue_map = build_residue_to_bases(cds_list)
    ccr_df = load_ccr_bed(ccr)
    byc = {c: dfc[['start','end','ccr_pct']].values.tolist() for c, dfc in ccr_df.groupby('chrom')}
    rows = []
    for pos, bases in sorted(residue_map.items()):
        vals = []
        for chrom, b0 in bases:
            for s,e,cc in byc.get(chrom, []):
                if s <= b0 < e:
                    vals.append(cc)
                    break
        mean_ccr = sum(vals)/len(vals) if vals else None
        rows.append({'position': pos, 'ccr_score': mean_ccr})
    df_out = pd.DataFrame(rows)
    df_out.to_csv(out/'ccr_by_residue.tsv', sep='\t', index=False)
    if df_out['ccr_score'].notna().any():
        plt.figure(figsize=(10,3))
        plt.plot(df_out['position'], df_out['ccr_score'], lw=1, color='#2ca02c')
        plt.axvline(100, color='red', ls='--', lw=1)
        plt.xlabel('Residue position')
        plt.ylabel('CCR percentile')
        plt.title('CCR per residue across MED12 (offline mapping)')
        plt.tight_layout()
        p = out/'ccr_by_residue.png'
        plt.savefig(p, dpi=300)
        try:
            plt.savefig(p.with_suffix('.svg'))
            plt.savefig(p.with_suffix('.pdf'))
        except Exception:
            pass
        plt.close()
    print('Offline CCR mapping ->', out/'ccr_by_residue.tsv')


if __name__ == '__main__':
    main()

