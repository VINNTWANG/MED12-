import json
import re
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def load_clinvar_hits(out_dir: Path):
    hits = []
    for p in sorted(out_dir.glob('myvariant_MED12_clinvar_page_*.json')):
        obj = json.loads(p.read_text(encoding='utf-8'))
        for h in obj.get('hits', []):
            cv = h.get('clinvar', {})
            # Collect HGVSp and clinical significance
            sig = cv.get('clinical_significance')
            if isinstance(sig, list):
                sig = ','.join(map(str, sig))
            # HGVSp may be nested in snpeff/ann
            hg = None
            sn = h.get('snpeff', {})
            ann = sn.get('ann', {})
            hg = ann.get('hgvs_p')
            # Some records may include dbNSFP hgvsp
            if not hg:
                dbn = h.get('dbnsfp', {})
                t = dbn.get('hgvsp')
                if isinstance(t, list) and t:
                    hg = t[0]
                elif isinstance(t, str):
                    hg = t
            if not hg or not isinstance(hg, str):
                continue
            m = re.match(r'p\.[A-Za-z]{1,3}(\d+)[A-Za-z\*]{1,3}', hg)
            if not m:
                continue
            pos = int(m.group(1))
            hits.append({'pos': pos, 'sig': sig or 'uncertain'})
    return pd.DataFrame(hits)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    df = load_clinvar_hits(out)
    if df.empty:
        print('No ClinVar hits parsed from myvariant MED12 pages')
        return
    # Categorize significance
    def cat(sig: str):
        s = str(sig).lower()
        if 'pathogenic' in s and 'likely' not in s:
            return 'Pathogenic'
        if 'likely pathogenic' in s:
            return 'Likely pathogenic'
        if 'benign' in s and 'likely' not in s:
            return 'Benign'
        if 'likely benign' in s:
            return 'Likely benign'
        if 'uncertain' in s:
            return 'VUS'
        return 'Other'
    df['cat'] = df['sig'].apply(cat)
    # Lollipop plot
    colors = {
        'Pathogenic': '#D73027',
        'Likely pathogenic': '#FC8D59',
        'VUS': '#7570B3',
        'Likely benign': '#91BFDB',
        'Benign': '#1B9E77',
        'Other': '#BBBBBB'
    }
    plt.figure(figsize=(12, 2.5))
    y = 1
    for c, sub in df.groupby('cat'):
        plt.vlines(sub['pos'], 0, y, colors=colors.get(c, '#999999'), lw=1.2, alpha=0.8)
        plt.scatter(sub['pos'], [y]*len(sub), color=colors.get(c, '#999999'), s=20, label=c, alpha=0.9)
    plt.axvline(100, color='red', ls='--', lw=1)
    plt.yticks([])
    plt.xlabel('Amino acid position (MED12)')
    plt.title('ClinVar variants along MED12 (lollipop, by significance)')
    handles, labels = plt.gca().get_legend_handles_labels()
    bylabel = dict(zip(labels, handles))
    plt.legend(bylabel.values(), bylabel.keys(), bbox_to_anchor=(1.02,1), loc='upper left', frameon=False)
    plt.tight_layout()
    p = out/'clinvar_lollipop_med12.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('ClinVar lollipop ->', p)


if __name__ == '__main__':
    main()

