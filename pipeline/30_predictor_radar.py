from pathlib import Path
import re
import math
import pandas as pd
import matplotlib.pyplot as plt


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    tsv = out/'myvariant_d100.tsv'
    if not tsv.exists():
        print('myvariant_d100.tsv not found')
        return
    df = pd.read_csv(tsv, sep='\t')
    # Find D100I row
    def is_d100i(s: str):
        if not isinstance(s, str):
            return False
        return bool(re.search(r'p\.[A-Za-z]{1,3}100I(le)?', s)) or ('D100I' in s)
    r = df[df['HGVSp'].apply(is_d100i)]
    if r.empty:
        print('D100I not found in myvariant_d100.tsv')
        return
    row = r.iloc[0]
    # Collect predictors and normalize to [0,1]
    def fval(x):
        try:
            return float(x)
        except Exception:
            return None
    cadd = fval(row.get('CADD_phred'))
    revel = fval(row.get('REVEL'))
    sift = fval(row.get('SIFT_score'))
    poly = fval(row.get('PolyPhen_score'))
    phyloP = fval(row.get('phyloP_100way'))
    phast = fval(row.get('phastCons_100way'))
    labels = []
    vals = []
    if cadd is not None:
        labels.append('CADD'); vals.append(min(cadd/40.0,1.0))
    if revel is not None:
        labels.append('REVEL'); vals.append(revel)
    if sift is not None:
        labels.append('SIFT(inv)'); vals.append(1.0 - sift)
    if poly is not None:
        labels.append('PolyPhen'); vals.append(poly)
    if phyloP is not None:
        labels.append('phyloP/10'); vals.append(min(phyloP/10.0,1.0))
    if phast is not None:
        labels.append('phastCons'); vals.append(phast)
    if not labels:
        print('No prediction scores available for D100I')
        return
    N = len(labels)
    angles = [n/float(N)*2*math.pi for n in range(N)]
    angles += angles[:1]
    vals += vals[:1]
    fig = plt.figure(figsize=(5,5))
    ax = plt.subplot(111, polar=True)
    ax.plot(angles, vals, color='#D73027', linewidth=2)
    ax.fill(angles, vals, color='#D73027', alpha=0.25)
    ax.set_xticks([n/float(N)*2*math.pi for n in range(N)])
    ax.set_xticklabels(labels)
    ax.set_yticklabels([])
    ax.set_title('D100I multi-predictor radar (normalized)')
    p = out/'d100i_predictor_radar.png'
    plt.tight_layout()
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('Predictor radar ->', p)


if __name__ == '__main__':
    main()

