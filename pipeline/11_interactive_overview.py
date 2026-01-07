from pathlib import Path
import pandas as pd
import numpy as np


def load_config():
    from utils_config import load_config as _load
    return _load()


def read_am(tsv: Path) -> pd.DataFrame:
    header = "Uniprot ACC\tEntry name\tGene name\tEnsemble id\tprotein variant\tis_snv\ta.a.1\tposition\ta.a.2\tpathogenicity score\tpathogenicity class"
    cols = [c.strip() for c in header.split('\t')]
    df = pd.read_csv(tsv, sep='\t', comment='#', names=cols)
    df.columns = [c.strip().lstrip('# ').strip() for c in df.columns]
    return df


def main():
    # Plotly import
    try:
        import plotly.graph_objects as go
        from plotly.subplots import make_subplots
    except Exception:
        print('Plotly not installed. Install with: python -m pip install plotly kaleido')
        return

    cfg = load_config()
    base = Path(__file__).parent
    out = (base / Path(cfg['out_dir'])).resolve()
    out.mkdir(parents=True, exist_ok=True)
    am = (base / Path(cfg['alpha_missense_file'])).resolve()
    df = read_am(am)

    # Scatter prep
    np.random.seed(1)
    df['position_jitter'] = df['position'] + np.random.uniform(-0.5, 0.5, size=len(df))
    color_map = {
        'likely_pathogenic': '#D73027',
        'ambiguous': '#7570B3',
        'likely_benign': '#1B9E77'
    }
    size_map = {'likely_pathogenic': 6, 'ambiguous': 4, 'likely_benign': 3}

    # Per-position lines
    g = df.groupby('position')['pathogenicity score']
    dfp = pd.DataFrame({'position': g.mean().index, 'mean_score': g.mean().values, 'frac_ge_0_9': (g.apply(lambda s: (s >= 0.9).mean())).values})

    # Domains (optional)
    dom = out / 'domains_parsed.tsv'
    if not dom.exists():
        try:
            import subprocess
            subprocess.run(['python', str(base / '04_domains_map.py')], check=False)
        except Exception:
            pass
    domains = None
    if dom.exists():
        domains = pd.read_csv(dom, sep='\t')

    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.7, 0.3], vertical_spacing=0.05)

    # Scatter by class
    for cls, sub in df.groupby('pathogenicity class'):
        fig.add_trace(go.Scattergl(x=sub['position_jitter'], y=sub['pathogenicity score'], mode='markers', name=str(cls),
                                   marker=dict(color=color_map.get(cls, '#999999'), size=size_map.get(cls, 4), opacity=0.35)), row=1, col=1)

    # Lines
    fig.add_trace(go.Scatter(x=dfp['position'], y=dfp['mean_score'], mode='lines', name='Mean score', line=dict(color='#1f77b4')), row=2, col=1)
    fig.add_trace(go.Scatter(x=dfp['position'], y=dfp['frac_ge_0_9'], mode='lines', name='Frac >= 0.9', line=dict(color='#d62728')), row=2, col=1)

    # Thresholds and D100
    fig.add_hline(y=0.7, line_dash='dot', line_color='#D73027', row=1, col=1)
    fig.add_hline(y=0.3, line_dash='dot', line_color='#1B9E77', row=1, col=1)
    fig.add_vline(x=100, line_dash='dot', line_color='red', row=1, col=1)
    fig.add_vline(x=100, line_dash='dot', line_color='red', row=2, col=1)

    # Domain bars
    if domains is not None:
        for _, r in domains.iterrows():
            fig.add_shape(type='rect', x0=r['Start'], x1=r['End'], y0=0, y1=1, xref='x2', yref='y2', fillcolor='lightgrey', opacity=0.3, line=dict(width=0))
            fig.add_annotation(x=(r['Start']+r['End'])/2, y=0.95, xref='x2', yref='y2', text=str(r['Domain']), showarrow=False, font=dict(size=9))

    fig.update_layout(height=700, width=1100, title='MED12 AlphaMissense: variants and per-position trends', legend=dict(orientation='h'))
    html = out / 'interactive_overview.html'
    fig.write_html(str(html))
    try:
        fig.write_image(str(out / 'interactive_overview.png'), scale=2, width=1100, height=700)
    except Exception as e:
        print('PNG export needs kaleido: python -m pip install kaleido')
    print('Interactive overview ->', html)


if __name__ == '__main__':
    main()

