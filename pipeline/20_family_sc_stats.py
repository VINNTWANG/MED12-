from pathlib import Path
import json
import pandas as pd
import numpy as np


def major_group(cell_type: str) -> str:
    ct = str(cell_type).lower()
    if any(k in ct for k in ['excit', 'pyramidal']):
        return 'Excitatory neuron'
    if any(k in ct for k in ['inhib', 'gaba', 'interneuron', 'purkinje']):
        return 'Inhibitory neuron'
    if 'neuron' in ct:
        return 'Neuron (other)'
    if 'astro' in ct:
        return 'Astrocyte'
    if 'oligo' in ct and 'precursor' not in ct and 'opc' not in ct:
        return 'Oligodendrocyte'
    if 'opc' in ct or 'precursor' in ct:
        return 'OPC'
    if 'microglia' in ct or 'macrophage' in ct:
        return 'Microglia/Macrophage'
    if 'endothel' in ct:
        return 'Endothelial'
    if 'pericyte' in ct:
        return 'Pericyte'
    if 'ependym' in ct:
        return 'Ependymal'
    if 'schwann' in ct:
        return 'Schwann cell'
    return 'Other/non-brain'


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    path = out/'hpa_family_sc_brain_long.tsv'
    if not path.exists():
        print('Run 19_hpa_family_expression.py first')
        return
    df = pd.read_csv(path, sep='\t')
    # group label
    df['group'] = df['cell_type'].apply(major_group)
    # Median per (group, gene)
    med = df.groupby(['group','gene'])['expr'].median().reset_index()
    med.to_csv(out/'hpa_family_sc_group_medians.tsv', sep='\t', index=False)
    # Rank within group
    ranks = []
    for grp, sub in med.groupby('group'):
        sub2 = sub.sort_values('expr', ascending=False).reset_index(drop=True)
        for i, r in sub2.iterrows():
            ranks.append({'group': grp, 'gene': r['gene'], 'expr': r['expr'], 'rank': i+1})
    ranks_df = pd.DataFrame(ranks)
    ranks_df.to_csv(out/'hpa_family_sc_group_ranks.tsv', sep='\t', index=False)
    # Summary: how many groups where MED12 is top 1, top 2, etc.
    med12_rows = ranks_df[ranks_df['gene'].str.upper()=='MED12']
    total_groups = ranks_df['group'].nunique()
    top1 = int((med12_rows['rank']==1).sum())
    top2 = int((med12_rows['rank']<=2).sum())
    # Also extract neuronal groups only
    neuron_mask = ranks_df['group'].isin(['Excitatory neuron','Inhibitory neuron','Neuron (other)'])
    med12_neu = ranks_df[neuron_mask & (ranks_df['gene'].str.upper()=='MED12')]
    neuron_groups = ranks_df[neuron_mask]['group'].nunique()
    neu_top1 = int((med12_neu['rank']==1).sum())
    neu_top2 = int((med12_neu['rank']<=2).sum())

    # Coverage across brain cell types: count of cell types with expr >= threshold per gene
    long = pd.read_csv(out/'hpa_family_sc_brain_long.tsv', sep='\t')
    cov = []
    for thr in [0.5, 1.0, 2.0]:
        c = long.groupby('gene').apply(lambda d: int((pd.to_numeric(d['expr'], errors='coerce') >= thr).sum())).to_dict()
        cov.append((thr, c))
    coverage = {str(thr): cov_map for thr, cov_map in cov}

    summary = {
        'total_groups': total_groups,
        'MED12_top1_groups': top1,
        'MED12_top2_groups': top2,
        'neuron_groups': neuron_groups,
        'MED12_top1_neuron_groups': neu_top1,
        'MED12_top2_neuron_groups': neu_top2,
        'brain_celltype_coverage_counts': coverage,
    }
    (out/'hpa_family_sc_stats.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    print('Family single-cell stats ->', out/'hpa_family_sc_stats.json')


if __name__ == '__main__':
    main()
