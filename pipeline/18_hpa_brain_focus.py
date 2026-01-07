from pathlib import Path
import re
import pandas as pd
import matplotlib.pyplot as plt


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def major_group(cell_type: str) -> str:
    ct = cell_type.lower()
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


def is_brain_related(cell_type: str) -> bool:
    ct = cell_type.lower()
    return any(k in ct for k in ['neuron', 'astro', 'oligo', 'opc', 'microglia', 'endothel', 'pericyte', 'ependym', 'schwann'])


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    tsv = out / 'hpa_single_cell_MED12.tsv'
    if not tsv.exists():
        print('Run 17_parse_hpa_single_cell.py first')
        return
    df = pd.read_csv(tsv, sep='\t')
    # Brain-only subset
    df['is_brain'] = df['cell_type'].astype(str).apply(is_brain_related)
    brain = df[df['is_brain']].copy()
    if not brain.empty:
        brain.sort_values('expr', ascending=False).to_csv(out / 'hpa_med12_sc_brain.tsv', sep='\t', index=False)
        top = brain.head(25)
        plt.figure(figsize=(8.5,6.2))
        plt.barh(top['cell_type'][::-1], top['expr'][::-1], color='#4C78A8')
        plt.xlabel('nTPM')
        plt.title('HPA single cell (brain-related types): MED12')
        plt.grid(axis='x', color='#f0f0f0')
        plt.tight_layout()
        p = out / 'hpa_med12_sc_brain_bar.png'
        plt.savefig(p, dpi=300, bbox_inches='tight')
        try:
            plt.savefig(p.with_suffix('.svg'))
            plt.savefig(p.with_suffix('.pdf'))
        except Exception:
            pass
        plt.close()
    # Major group aggregation
    df['group'] = df['cell_type'].astype(str).apply(major_group)
    grp = df.groupby('group')['expr'].median().reset_index().sort_values('expr', ascending=False)
    grp.to_csv(out / 'hpa_med12_sc_groups.tsv', sep='\t', index=False)
    # Preferred order for major groups, if present
    pref_order = ['Excitatory neuron','Inhibitory neuron','Neuron (other)','Astrocyte','Oligodendrocyte','OPC','Microglia/Macrophage','Endothelial','Pericyte','Ependymal','Schwann cell']
    uniq = grp['group'].astype(str).unique().tolist()
    full_order = [g for g in pref_order if g in uniq] + [g for g in uniq if g not in pref_order]
    grp['group'] = pd.Categorical(grp['group'].astype(str), categories=full_order, ordered=True)
    grp = grp.sort_values('group')
    plt.figure(figsize=(8,4.2))
    plt.bar(grp['group'], grp['expr'], color='#1F77B4')
    plt.xticks(rotation=45, ha='right')
    plt.ylabel('Median nTPM')
    plt.title('MED12 expression across major cell-type groups (HPA)')
    plt.grid(axis='y', color='#f0f0f0')
    plt.tight_layout()
    p2 = out / 'hpa_med12_sc_major_groups.png'
    plt.savefig(p2, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p2.with_suffix('.svg'))
        plt.savefig(p2.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('HPA brain-focused outputs ->', out)


if __name__ == '__main__':
    main()
