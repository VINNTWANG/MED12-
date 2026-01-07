"""
Parse local ClinVar and gnomAD variant files for MED12, producing compact summaries.

Inputs (optional; drop into ./data as per config.yaml):
- ClinVar: clinvar_variants_med12.tsv (columns include ClinicalSignificance, HGVSp/Protein_change)
- gnomAD variants: gnomad_variants_med12.tsv (columns include HGVSp, AF/popmax_af)
- gnomAD constraint: gnomad_constraint_med12.tsv (columns include pLI/LOEUF)
"""
import re
import json
from pathlib import Path
import pandas as pd
from utils_config import load_config


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def _extract_pos_from_hgvsp(hgvsp: str):
    if not isinstance(hgvsp, str):
        return None
    # Accept forms like p.Asp100Ile, p.D100I, MED12:p.D100I, NP_...:p.D100I
    m = re.search(r'p\.[A-Za-z]{1,3}(\d+)[A-Za-z\*]{1,3}', hgvsp)
    if m:
        try:
            return int(m.group(1))
        except ValueError:
            return None
    return None


def parse_clinvar(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep='\t|,', engine='python')
    cols = {c.lower(): c for c in df.columns}
    sig = cols.get('clinicalsignificance') or cols.get('clinical_significance') or list(df.columns)[0]
    hgvsp = cols.get('hgvsp') or cols.get('protein_change') or cols.get('hgvs_p') or list(df.columns)[1]
    out = df[[sig, hgvsp]].copy()
    out.columns = ['ClinicalSignificance', 'HGVSp']
    out['position'] = out['HGVSp'].apply(_extract_pos_from_hgvsp)
    return out


def parse_gnomad_variants(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep='\t|,', engine='python')
    cols = {c.lower(): c for c in df.columns}
    hgvsp = cols.get('hgvsp') or cols.get('protein_consequence') or list(df.columns)[0]
    af = cols.get('af') or cols.get('popmax_af') or list(df.columns)[-1]
    out = df[[hgvsp, af]].copy()
    out.columns = ['HGVSp', 'AF']
    out['position'] = out['HGVSp'].apply(_extract_pos_from_hgvsp)
    return out


def parse_gnomad_constraint(path: Path) -> dict:
    df = pd.read_csv(path, sep='\t|,', engine='python')
    # Heuristic: take first row
    row = df.iloc[0]
    keymap = {k.lower(): k for k in df.columns}
    out = {}
    for k in ['pli', 'loeuf', 'pnull', 'p_mis', 'p_syn']:
        if k in keymap:
            try:
                out[k.upper()] = float(row[keymap[k]])
            except Exception:
                out[k.upper()] = row[keymap[k]]
    return out


def main():
    cfg = load_config()
    out = Path(cfg['out_dir'])
    ensure_out(out)
    ext = cfg.get('external', {})

    # ClinVar
    clinvar_path = Path(ext.get('clinvar_file', ''))
    if clinvar_path and clinvar_path.exists():
        cv = parse_clinvar(clinvar_path)
        # Counts by significance
        counts = cv['ClinicalSignificance'].value_counts().rename_axis('ClinicalSignificance').reset_index(name='count')
        counts.to_csv(out / 'clinvar_med12_counts.tsv', sep='\t', index=False)
        # D100 in ClinVar
        d100 = cv[cv['position'] == 100]
        d100.to_csv(out / 'clinvar_d100.tsv', sep='\t', index=False)
        print('ClinVar parsed ->', out / 'clinvar_med12_counts.tsv')
    else:
        print('ClinVar file not found, skip.')

    # gnomAD variants
    gnomad_var_path = Path(ext.get('gnomad_variants', ''))
    if gnomad_var_path and gnomad_var_path.exists():
        gv = parse_gnomad_variants(gnomad_var_path)
        # Aggregate by position
        agg = gv.groupby('position').agg(n_variants=('HGVSp', 'count'), max_af=('AF', 'max')).reset_index()
        agg.to_csv(out / 'gnomad_med12_summary.tsv', sep='\t', index=False)
        gv[gv['position'] == 100].to_csv(out / 'gnomad_d100.tsv', sep='\t', index=False)
        print('gnomAD variants parsed ->', out / 'gnomad_med12_summary.tsv')
    else:
        print('gnomAD variant file not found, skip.')

    # gnomAD constraint
    gnomad_cst_path = Path(ext.get('gnomad_constraint', ''))
    if gnomad_cst_path and gnomad_cst_path.exists():
        cst = parse_gnomad_constraint(gnomad_cst_path)
        (out / 'gnomad_constraint.json').write_text(json.dumps(cst, ensure_ascii=False, indent=2), encoding='utf-8')
        print('gnomAD constraint parsed ->', out / 'gnomad_constraint.json')
    else:
        print('gnomAD constraint file not found, skip.')


if __name__ == '__main__':
    main()

