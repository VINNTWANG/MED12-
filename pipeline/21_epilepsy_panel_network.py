from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import networkx as nx


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)
    # Load STRING network (previously fetched)
    string_tsv = out / 'string_med12_network.tsv'
    if not string_tsv.exists():
        print('STRING network not found. Run fetch_string_reactome.py')
        return
    df = pd.read_csv(string_tsv, sep='\t')
    G = nx.Graph()
    for _, r in df.iterrows():
        a = str(r['A']).upper(); b = str(r['B']).upper(); s = float(r['score']) if pd.notna(r['score']) else 0.0
        if a==b: continue
        G.add_edge(a, b, weight=s)

    # Load epilepsy panel genes
    panel_files = sorted(out.glob('panelapp_*epilep*.tsv'))
    if not panel_files:
        panel_files = list(out.glob('panelapp_*.tsv'))
    genes = set()
    for p in panel_files:
        pdf = pd.read_csv(p, sep='\t')
        if 'symbol' in pdf.columns:
            genes |= set([str(x).upper() for x in pdf['symbol']])
    # Subgraph around MED12
    focus = set([n for n in G.nodes() if n=='MED12' or G.has_edge('MED12', n)])
    H = G.subgraph(focus).copy()
    # Mark epilepsy genes present in subgraph
    epi_in_H = [n for n in H.nodes() if n in genes]
    # Plot highlight
    pos = nx.spring_layout(H, seed=1)
    plt.figure(figsize=(6,6))
    nx.draw_networkx_edges(H, pos, alpha=0.2)
    node_colors = []
    node_sizes = []
    for n in H.nodes():
        if n=='MED12':
            node_colors.append('#D62728'); node_sizes.append(300)
        elif n in epi_in_H:
            node_colors.append('#FFD700'); node_sizes.append(220)
        else:
            node_colors.append('#1F77B4'); node_sizes.append(160)
    nx.draw_networkx_nodes(H, pos, node_color=node_colors, node_size=node_sizes)
    nx.draw_networkx_labels(H, pos, font_size=8)
    plt.title('STRING subnetwork: MED12 neighbors with Epilepsy panel genes highlighted')
    plt.axis('off')
    plt.tight_layout()
    out_png = out / 'string_med12_epilepsy_highlight.png'
    plt.savefig(out_png, dpi=300)
    try:
        plt.savefig(out_png.with_suffix('.svg'))
        plt.savefig(out_png.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    # Save metrics
    metrics = {
        'n_neighbors': H.number_of_nodes()-1,
        'epilepsy_genes_in_neighbors': len([n for n in H.nodes() if n in epi_in_H and n!='MED12']),
        'epilepsy_genes_list': epi_in_H,
    }
    (out / 'string_med12_epilepsy_metrics.json').write_text(str(metrics), encoding='utf-8')
    print('Epilepsy panel overlay done ->', out_png)


if __name__ == '__main__':
    main()

