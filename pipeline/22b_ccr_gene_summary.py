from pathlib import Path
import gzip
import pandas as pd
import matplotlib.pyplot as plt


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def load_ccr(path: Path) -> pd.DataFrame:
    opener = gzip.open if path.suffix == '.gz' else open
    rows = []
    with opener(path, 'rt', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            # expected: chrom, start, end, ccr_pct, gene, ranges, ...
            if len(parts) < 6:
                continue
            chrom, start, end, ccr_pct, gene, ranges = parts[:6]
            try:
                ccr_pct = float(ccr_pct)
            except Exception:
                continue
            rows.append((chrom.replace('chr',''), int(start), int(end), ccr_pct, gene))
    return pd.DataFrame(rows, columns=['chrom','start','end','ccr_pct','gene'])


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    gene = 'MED12'
    ccr_path = base/'data'/'constraint'/'ccr.bed.gz'
    if not ccr_path.exists():
        ccr_path = base/'data'/'constraint'/'ccr.bed'
    if not ccr_path.exists():
        print('No CCR bed found at pipeline/data/constraint')
        return
    df = load_ccr(ccr_path)
    sub = df[df['gene'].astype(str).str.upper()==gene]
    if sub.empty:
        print('No CCR records for MED12 in CCR bed')
        return
    # Summary stats
    summary = sub['ccr_pct'].describe()
    (out/'ccr_MED12_summary.tsv').write_text(summary.to_string(), encoding='utf-8')
    # Histogram
    plt.figure(figsize=(6,3))
    plt.hist(sub['ccr_pct'], bins=40, color='#2ca02c', alpha=0.8)
    plt.xlabel('CCR percentile')
    plt.ylabel('Count (segments)')
    plt.title('MED12 CCR percentile distribution (segment-level)')
    plt.tight_layout()
    p = out/'ccr_MED12_hist.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('CCR gene summary ->', out/'ccr_MED12_summary.tsv')


if __name__ == '__main__':
    main()

