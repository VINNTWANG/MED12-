from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


def load_config():
    from utils_config import load_config as _load
    return _load()


def parse_pdb_calpha(pdb_path: Path):
    xs, ys, zs, resi, plddt = [], [], [], [], []
    with open(pdb_path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line.startswith('ATOM'):
                continue
            atom = line[12:16].strip()
            if atom != 'CA':
                continue
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            b = float(line[60:66])  # AlphaFold pLDDT
            r = int(line[22:26])
            xs.append(x); ys.append(y); zs.append(z); resi.append(r); plddt.append(b)
    return np.array(xs), np.array(ys), np.array(zs), np.array(resi), np.array(plddt)


def rotate_to_face(x, y, z, target_idx):
    """
    Rotate coordinates so that the vector from centroid to target point aligns with +Z axis.
    Uses Rodrigues' rotation formula.
    """
    P = np.vstack([x, y, z])  # (3, N)
    centroid = P.mean(axis=1)
    v = P[:, target_idx] - centroid
    v_norm = np.linalg.norm(v)
    if v_norm == 0:
        return x, y, z
    v = v / v_norm
    k = np.array([0.0, 0.0, 1.0])
    c = float(np.dot(v, k))
    if c > 0.999:  # already aligned
        return x, y, z
    if c < -0.999:  # opposite: rotate 180 deg around X axis
        R = np.array([[1,0,0],[0,-1,0],[0,0,-1]], dtype=float)
        Pr = R @ (P - centroid[:,None]) + centroid[:,None]
        return Pr[0], Pr[1], Pr[2]
    axis = np.cross(v, k)
    s = np.linalg.norm(axis)
    axis = axis / s
    K = np.array([[0, -axis[2], axis[1]],
                  [axis[2], 0, -axis[0]],
                  [-axis[1], axis[0], 0]])
    R = np.eye(3) + K + K @ K * ((1 - c) / (s**2))
    Pr = R @ (P - centroid[:,None]) + centroid[:,None]
    return Pr[0], Pr[1], Pr[2]


def main():
    cfg = load_config()
    base = Path(__file__).parent
    out = (base/'out').resolve(); out.mkdir(parents=True, exist_ok=True)
    pdb = (base/Path(cfg['alphafold_pdb'])).resolve()
    if not pdb.exists():
        print('PDB not found:', pdb)
        return
    x,y,z,resi,pl = parse_pdb_calpha(pdb)
    if len(resi)==0:
        print('No C-alpha atoms parsed')
        return
    # Normalize pLDDT to 0..1 for colormap
    pln = np.clip(pl/100.0, 0, 1)

    def base_plot(ax):
        ax.plot(x, y, z, color='lightgray', lw=0.5, alpha=0.6)
        sc = ax.scatter(x, y, z, c=pln, cmap='viridis', s=8, alpha=0.9)
        return sc

    def stylize(ax):
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.set_pane_color((1,1,1,0.0))
            try:
                axis._axinfo['grid'].update({'color':  (0.9,0.9,0.9,0.3)})
            except Exception:
                pass

    # Main view with colorbar
    fig = plt.figure(figsize=(7,6))
    ax = fig.add_subplot(111, projection='3d')
    sc = base_plot(ax)
    cb = plt.colorbar(sc, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label('pLDDT')
    mask_dom = (resi>=30) & (resi<=141)
    ax.plot(x[mask_dom], y[mask_dom], z[mask_dom], color='#FF7F0E', lw=2.0, alpha=0.9, zorder=5)
    m100 = (resi==100)
    if m100.any():
        ax.scatter(x[m100], y[m100], z[m100], color='red', s=120, alpha=1.0, zorder=10)
        ax.text(x[m100][0], y[m100][0], z[m100][0], ' D100', color='red')
    ax.set_title('AlphaFold (Cα) with pLDDT, CDK8-binding and D100')
    stylize(ax)
    plt.tight_layout()
    p = out/'structure_calpha_plddt.png'
    plt.savefig(p, dpi=300)
    try:
        plt.savefig(p.with_suffix('.svg'))
        plt.savefig(p.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()

    # Front/side/top views（对齐使 D100 朝向 +Z，提高可见性）
    def save_view(filename: Path, elev, azim):
        fig = plt.figure(figsize=(6,5))
        ax = fig.add_subplot(111, projection='3d')
        base_plot(ax)
        ax.plot(x[mask_dom], y[mask_dom], z[mask_dom], color='#FF7F0E', lw=2.0, alpha=0.9, zorder=5)
        if m100.any():
            ax.scatter(x[m100], y[m100], z[m100], color='red', s=180, alpha=1.0, zorder=10, depthshade=False)
            ax.text(x[m100][0], y[m100][0], z[m100][0], ' D100', color='red')
        ax.view_init(elev=elev, azim=azim)
        stylize(ax)
        plt.tight_layout()
        plt.savefig(filename, dpi=300)
        try:
            plt.savefig(filename.with_suffix('.svg'))
            plt.savefig(filename.with_suffix('.pdf'))
        except Exception:
            pass
        plt.close()

    # Heuristic: use a shallow elevation and different azimuths; pick one as 'front'
    # Compute rotated coords so that D100 faces viewer
    if m100.any():
        idx100 = int(np.where(m100)[0][0])
        xr, yr, zr = rotate_to_face(x, y, z, idx100)
        # Overwrite x,y,z temporarily for front view
        x_old, y_old, z_old = x, y, z
        x, y, z = xr, yr, zr
        # Recompute masks with same residue indexes
        save_view(out/'structure_calpha_plddt_front.png', elev=0, azim=-90)
        # restore
        x, y, z = x_old, y_old, z_old
    else:
        save_view(out/'structure_calpha_plddt_front.png', elev=15, azim=-60)
    save_view(out/'structure_calpha_plddt_side.png', elev=15, azim=30)
    save_view(out/'structure_calpha_plddt_top.png', elev=80, azim=-60)

    # Zoomed local view (80�?20)
    mask_local = (resi>=80) & (resi<=120)
    fig = plt.figure(figsize=(6,5))
    ax = fig.add_subplot(111, projection='3d')
    ax.plot(x[mask_local], y[mask_local], z[mask_local], color='#6baed6', lw=2.0, alpha=0.9)
    if m100.any():
        ax.scatter(x[m100], y[m100], z[m100], color='red', s=200, alpha=1.0)
        ax.text(x[m100][0], y[m100][0], z[m100][0], ' D100', color='red')
    ax.view_init(elev=20, azim=-60)
    stylize(ax)
    ax.set_title('Zoom: residues 80�?20 with D100')
    plt.tight_layout()
    pz = out/'structure_calpha_zoom80_120.png'
    plt.savefig(pz, dpi=300)
    try:
        plt.savefig(pz.with_suffix('.svg'))
        plt.savefig(pz.with_suffix('.pdf'))
    except Exception:
        pass
    plt.close()
    print('Structure figure ->', p)


if __name__ == '__main__':
    main()

