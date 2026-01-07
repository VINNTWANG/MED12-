from pathlib import Path
import io
import zipfile
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns


def parse_family_yaml(path: Path):
    entries = []
    cur = {}
    for raw in path.read_text(encoding='utf-8').splitlines():
        s = raw.strip()
        if not s or s.startswith('#'):
            continue
        if s.startswith('family:'):
            continue
        if s.startswith('- '):
            if cur:
                entries.append(cur)
                cur = {}
            rest = s[2:].strip()
            if rest and ':' in rest:
                k, v = rest.split(':', 1)
                cur[k.strip()] = v.strip().strip('\"\'')
            continue
        if ':' in s:
            k, v = s.split(':', 1)
            cur[k.strip()] = v.strip().strip('\"\'')
    if cur:
        entries.append(cur)
    return entries


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def read_hpa_zip(zip_path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(zip_path, 'r') as zf:
        name = next((n for n in zf.namelist() if n.endswith('.tsv')), None)
        if not name:
            raise FileNotFoundError('No TSV file inside zip')
        with zf.open(name) as f:
            data = f.read()
    df = pd.read_csv(io.BytesIO(data), sep='\t')
    return df


def is_brain_related(cell_type: str) -> bool:
    ct = str(cell_type).lower()
    return any(k in ct for k in ['neuron', 'astro', 'oligo', 'opc', 'microglia', 'endothel', 'pericyte', 'ependym', 'schwann'])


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


def plot_family_brain_heatmap(df_long: pd.DataFrame, out_dir: Path, top_celltypes=20):
    # Pivot cell_type x gene (median)
    pivot = df_long.pivot_table(index='cell_type', columns='gene', values='expr', aggfunc='median')
    # Select top brain cell types by max across genes
    if pivot.shape[0] > top_celltypes:
        order = pivot.max(axis=1).sort_values(ascending=False).index[:top_celltypes]
        pivot = pivot.loc[order]
    # Raw median heatmap
    plt.figure(figsize=(8.6, max(4, 0.32*len(pivot))))
    ax = sns.heatmap(pivot, cmap='viridis', linewidths=0.1, linecolor='white', cbar_kws={'label': 'Median nTPM'})
    plt.title('HPA single-cell (brain types) – Median expression')
    plt.xlabel('Gene')
    plt.ylabel('Cell type')
    plt.tight_layout()
    raw_png = out_dir/'hpa_family_sc_brain_heatmap_raw.png'
    plt.savefig(raw_png, dpi=300)
    try:
        plt.savefig(raw_png.with_suffix('.svg'))
        plt.savefig(raw_png.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()

    # Z-score per gene across cell types (column-wise standardization)
    z = (pivot - pivot.mean(axis=0)) / pivot.std(axis=0).replace(0, np.nan)
    z = z.clip(lower=-2.5, upper=2.5)
    plt.figure(figsize=(8.6, max(4, 0.32*len(z))))
    ax = sns.heatmap(z, cmap='vlag', center=0, linewidths=0.1, linecolor='white', cbar_kws={'label': 'z-score (per gene)'})
    plt.title('HPA single-cell (brain types) – Standardized per gene (z)')
    plt.xlabel('Gene')
    plt.ylabel('Cell type')
    plt.tight_layout()
    z_png = out_dir/'hpa_family_sc_brain_heatmap.png'
    plt.savefig(z_png, dpi=300)
    try:
        plt.savefig(z_png.with_suffix('.svg'))
        plt.savefig(z_png.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()


def plot_family_major_groups(df_long: pd.DataFrame, out_png: Path):
    df_long['group'] = df_long['cell_type'].apply(major_group)
    grp = df_long.groupby(['group','gene'])['expr'].median().reset_index()
    # order groups by overall median across genes
    order = grp.groupby('group')['expr'].median().sort_values(ascending=False).index
    grp['group'] = pd.Categorical(grp['group'], categories=list(order), ordered=True)
    plt.figure(figsize=(10, 4.5))
    sns.barplot(data=grp, x='group', y='expr', hue='gene')
    plt.xticks(rotation=45, ha='right')
    plt.ylabel('Median nTPM')
    plt.title('HPA single-cell: major brain cell-type groups (MED12 family)')
    plt.legend(bbox_to_anchor=(1.02,1), loc='upper left', frameon=False)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300)
    try:
        plt.savefig(out_png.with_suffix('.svg'))
        plt.savefig(out_png.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    fam = parse_family_yaml(base/'family.yaml')
    genes = [e.get('gene') for e in fam if e.get('gene')]
    genes = [g for g in genes if g is not None]
    genes_u = [g.upper() for g in genes]

    zip_path = base / 'data' / 'scrna' / 'hpa_single_cell_type.tsv.zip'
    if not zip_path.exists():
        print('Missing HPA single-cell zip (hpa_single_cell_type.tsv.zip) under pipeline/data/scrna')
        return
    df = read_hpa_zip(zip_path)
    # Expect long format with ['Gene','Gene name','Cell type','nTPM']
    if not {'Gene','Gene name','Cell type','nTPM'}.issubset(df.columns):
        print('Unexpected HPA columns; got:', list(df.columns)[:6])
        return
    df['Gene name'] = df['Gene name'].astype(str)
    # Filter family genes
    sub = df[df['Gene name'].str.upper().isin(genes_u)].copy()
    sub = sub.rename(columns={'Gene name':'gene','Cell type':'cell_type','nTPM':'expr'})
    sub['expr'] = pd.to_numeric(sub['expr'], errors='coerce')
    sub = sub.dropna(subset=['expr'])
    # Save long table
    sub[['gene','cell_type','expr']].to_csv(out/'hpa_family_sc_long.tsv', sep='\t', index=False)
    # Brain-only
    sub_brain = sub[sub['cell_type'].apply(is_brain_related)].copy()
    sub_brain[['gene','cell_type','expr']].to_csv(out/'hpa_family_sc_brain_long.tsv', sep='\t', index=False)
    # Heatmap
    if not sub_brain.empty:
        plot_family_brain_heatmap(sub_brain, out, top_celltypes=20)
        plot_family_major_groups(sub_brain, out/'hpa_family_sc_major_groups.png')
    print('HPA family single-cell outputs ->', out)


if __name__ == '__main__':
    main()
