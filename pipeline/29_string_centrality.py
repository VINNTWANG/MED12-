from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import networkx as nx


MODULE_GENES = {'MED12','MED12L','MED13','MED13L','CDK8','CDK19','CCNC'}


def ensure_out(p: Path):
    p.mkdir(parents=True, exist_ok=True)


def main():
    base = Path(__file__).parent
    out = (base/'out').resolve()
    ensure_out(out)

    string_tsv = out/'string_med12_network.tsv'
    if not string_tsv.exists():
        print('string_med12_network.tsv not found')
        return
    df = pd.read_csv(string_tsv, sep='\t')
    G = nx.Graph()
    for _, r in df.iterrows():
        a = str(r['A']).upper(); b = str(r['B']).upper(); s = float(r['score']) if pd.notna(r['score']) else 0.0
        if a==b: continue
        G.add_edge(a,b,weight=s)

    # Focus subgraph: MED12 and its neighbors
    focus = {n for n in G.nodes() if n=='MED12' or G.has_edge('MED12', n)}
    H = G.subgraph(focus).copy()
    deg = dict(H.degree())
    btw = nx.betweenness_centrality(H, normalized=True)
    clo = nx.closeness_centrality(H)
    rows = []
    for n in H.nodes():
        rows.append({'gene': n, 'degree': deg.get(n,0), 'betweenness': btw.get(n,0.0), 'closeness': clo.get(n,0.0), 'is_module': n in MODULE_GENES, 'is_MED12': n=='MED12'})
    dfm = pd.DataFrame(rows).sort_values('degree', ascending=False)
    dfm.to_csv(out/'string_med12_centrality.tsv', sep='\t', index=False)

    # Bar plot degree (top 15)
    top = dfm.head(15)
    colors = ['#D62728' if g=='MED12' else ('#FF7F0E' if m else '#1F77B4') for g,m in zip(top['gene'], top['is_module'])]
    plt.figure(figsize=(8,4))
    plt.bar(top['gene'], top['degree'], color=colors)
    plt.xticks(rotation=45, ha='right')
    plt.ylabel('Degree')
    plt.title('STRING subnetwork centrality (degree)')
    plt.tight_layout()
    p = out/'string_med12_centrality_bar.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('Centrality ->', p)


if __name__ == '__main__':
    main()

