from pathlib import Path
import pandas as pd
from utils_config import load_config


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def main():
    cfg = load_config()
    out = Path(cfg['out_dir'])
    ensure_out(out)

    base = Path(__file__).parent
    dom_csv = (base / Path(cfg.get('domains_csv', ''))).resolve()
    if not dom_csv.exists():
        print('Domain CSV not found, skip:', dom_csv)
        return
    df = pd.read_csv(dom_csv)
    # Try to normalize columns heuristically
    cols = {c.lower().strip(): c for c in df.columns}
    start = cols.get('start') or cols.get('start_aa') or list(df.columns)[1]
    end = cols.get('end') or cols.get('end_aa') or list(df.columns)[2]
    name = cols.get('domain') or cols.get('name') or list(df.columns)[0]
    out_df = df[[name, start, end]].copy()
    out_df.columns = ['Domain', 'Start', 'End']
    out_df['Source'] = dom_csv.name
    out_df.to_csv(out / 'domains_parsed.tsv', sep='\t', index=False)
    print('Domains parsed ->', out / 'domains_parsed.tsv')


if __name__ == '__main__':
    main()
