from pathlib import Path
import json
import matplotlib.pyplot as plt
from utils_config import load_config


def ensure_out(dirpath: Path):
    dirpath.mkdir(parents=True, exist_ok=True)


def parse_pdb_plddt(pdb_path: Path):
    if not pdb_path.exists():
        raise FileNotFoundError(f"PDB not found: {pdb_path}")
    # AlphaFold stores pLDDT in the B-factor column of ATOM records
    # We'll average pLDDT per residue index.
    residue_to_scores = {}
    with open(pdb_path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line.startswith('ATOM'):  # skip HETATM, REMARK, etc.
                continue
            resseq = line[22:26].strip()
            bfac = line[60:66].strip()
            try:
                resi = int(resseq)
                plddt = float(bfac)
            except ValueError:
                continue
            residue_to_scores.setdefault(resi, []).append(plddt)
    positions = sorted(residue_to_scores.keys())
    plddt_mean = [sum(residue_to_scores[p]) / len(residue_to_scores[p]) for p in positions]
    return positions, plddt_mean


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base / Path(cfg['out_dir'])).resolve()
    ensure_out(out)

    base = Path(__file__).parent
    pdb = (base / Path(cfg['alphafold_pdb'])).resolve()
    positions, plddt = parse_pdb_plddt(pdb)

    # Plot
    plt.figure(figsize=(10, 3))
    plt.plot(positions, plddt, color='#1f77b4', lw=1)
    plt.axvline(100, color='red', lw=1, ls='--')
    # Annotate pLDDT at 100 if available
    if 100 in positions:
        idx = positions.index(100)
        plt.scatter([100], [plddt[idx]], color='red', zorder=3)
        plt.text(100, plddt[idx]+2, f"100:{plddt[idx]:.1f}", ha='center', va='bottom', fontsize=8)
    plt.ylim(0, 100)
    plt.ylabel('pLDDT')
    plt.xlabel('Residue position')
    plt.title('AlphaFold pLDDT across MED12')
    plt.tight_layout()
    plt.savefig(out / 'plddt_vs_position.png', dpi=300)
    plt.close()

    # Summary JSON
    import numpy as np
    summary = {
        'n_residues': int(len(positions)),
        'median_plddt': float(np.median(plddt)) if plddt else None,
        'plddt_at_100': float(plddt[positions.index(100)]) if 100 in positions else None,
    }
    with open(out / 'structure_summary.json', 'w', encoding='utf-8') as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print('Structure outputs written to', out)


if __name__ == '__main__':
    main()
