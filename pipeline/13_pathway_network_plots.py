from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


MODULE_GENES = {'MED12','MED12L','MED13','MED13L','CDK8','CDK19','CCNC'}


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def plot_reactome_bar(reactome_tsv: Path, out_png: Path, topn=15):
    df = pd.read_csv(reactome_tsv, sep='\t')
    # Prefer FDR if available; otherwise, rank by EntitiesFound or EntitiesRatio
    df_FDR = df[pd.to_numeric(df.get('FDR'), errors='coerce').notna()].copy() if 'FDR' in df.columns else pd.DataFrame()
    if not df_FDR.empty:
        df_FDR['FDR'] = df_FDR['FDR'].astype(float)
        dfp = df_FDR.sort_values('FDR').head(topn)
        if dfp.empty:
            return
        dfp['neglog10FDR'] = -np.log10(dfp['FDR'].replace(0, np.nan))
        vals = dfp['neglog10FDR']
        xlabel = '-log10(FDR)'
    else:
        # fallback
        metric = 'EntitiesFound' if 'EntitiesFound' in df.columns else ('EntitiesRatio' if 'EntitiesRatio' in df.columns else None)
        if metric is None:
            return
        dfp = df.sort_values(metric, ascending=False).head(topn)
        vals = dfp[metric]
        xlabel = metric
    plt.figure(figsize=(8, 5))
    plt.barh(dfp['Pathway'][::-1], vals[::-1], color='#4C78A8')
    plt.xlabel(xlabel)
    plt.title('Reactome enrichment (STRING neighborhood)')
    plt.tight_layout()
    plt.savefig(out_png, dpi=300)
    try:
        plt.savefig(out_png.with_suffix('.svg'))
        plt.savefig(out_png.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()


def plot_string_network(string_tsv: Path, out_png: Path):
    import networkx as nx
    df = pd.read_csv(string_tsv, sep='\t')
    G = nx.Graph()
    for _, r in df.iterrows():
        a = str(r['A']).upper(); b = str(r['B']).upper(); s = float(r['score']) if not pd.isna(r['score']) else 0.0
        if a==b: continue
        G.add_edge(a,b,weight=s)
    # Focus subgraph around MED12 (2-hop)
    if 'MED12' in G:
        # include neighbors of MED12 and of module genes
        nodes = set([ 'MED12' ])
        nodes |= set(G.neighbors('MED12'))
        for g in MODULE_GENES:
            if g in G:
                nodes.add(g)
                nodes |= set(G.neighbors(g))
        H = G.subgraph(nodes).copy()
    else:
        H = G
    pos = nx.spring_layout(H, seed=1)
    deg = dict(H.degree())
    sizes = [80 + 20*deg[n] for n in H.nodes()]
    colors = ['#D62728' if n=='MED12' else ('#FF7F0E' if n in MODULE_GENES else '#1F77B4') for n in H.nodes()]
    plt.figure(figsize=(7,6))
    nx.draw_networkx_edges(H, pos, alpha=0.2)
    nx.draw_networkx_nodes(H, pos, node_size=sizes, node_color=colors, alpha=0.9)
    nx.draw_networkx_labels(H, pos, font_size=8)
    plt.title('STRING neighborhood network (Mediator module highlighted)')
    plt.axis('off')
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
    reactome_tsv = out / 'reactome_from_string.tsv'
    string_tsv = out / 'string_med12_network.tsv'
    if reactome_tsv.exists():
        plot_reactome_bar(reactome_tsv, out / 'reactome_top15_bar.png', topn=15)
        print('Reactome bar plot ->', out / 'reactome_top15_bar.png')
    else:
        print('Reactome TSV not found; skip plot')
    if string_tsv.exists():
        plot_string_network(string_tsv, out / 'string_network_mediator.png')
        print('STRING network plot ->', out / 'string_network_mediator.png')
    else:
        print('STRING TSV not found; skip network')


if __name__ == '__main__':
    main()
