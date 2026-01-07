from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
from matplotlib import cm


def load_config():
    try:
        from utils_config import load_config as _load
        return _load()
    except Exception:
        return {'alphafold_pdb': '../AF-Q93074-2-F1-model_v6.pdb', 'out_dir': './out'}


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


def equal_aspect_3d(ax, x, y, z, pad=2.0):
    xr = [np.min(x), np.max(x)]
    yr = [np.min(y), np.max(y)]
    zr = [np.min(z), np.max(z)]
    xc = np.mean(xr); yc = np.mean(yr); zc = np.mean(zr)
    r = max(xr[1]-xr[0], yr[1]-yr[0], zr[1]-zr[0]) / 2.0 + pad
    ax.set_xlim(xc - r, xc + r)
    ax.set_ylim(yc - r, yc + r)
    ax.set_zlim(zc - r, zc + r)


def rotate_to_face(x, y, z, target_idx):
    P = np.vstack([x, y, z])
    centroid = P.mean(axis=1)
    v = P[:, target_idx] - centroid
    v_norm = np.linalg.norm(v)
    if v_norm == 0:
        return x, y, z
    v = v / v_norm
    k = np.array([0.0, 0.0, 1.0])
    c = float(np.dot(v, k))
    if c > 0.999:
        return x, y, z
    if c < -0.999:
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


def style():
    plt.rcParams.update({
        'font.family': 'Arial',
        'font.size': 10,
        'axes.titlesize': 11,
        'axes.labelsize': 9,
        'figure.dpi': 300,
    })


def main():
    style()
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
    pln = np.clip(pl/100.0, 0, 1)
    m100 = (resi==100)

    def stylize(ax):
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.set_pane_color((1,1,1,0.0))
            try:
                axis._axinfo['grid'].update({'color':  (0.9,0.9,0.9,0.3)})
            except Exception:
                pass
        for t in [ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane]:
            try:
                t.set_edgecolor((1,1,1,0))
            except Exception:
                pass

    # Overview
    fig = plt.figure(figsize=(7.0,6.2))
    ax = fig.add_subplot(111, projection='3d')
    ax.plot(x, y, z, color='lightgray', lw=0.6, alpha=0.6)
    sc = ax.scatter(x, y, z, c=pln, cmap='viridis', s=10, alpha=0.95)
    cb = plt.colorbar(sc, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label('pLDDT')
    # CDK8-binding region
    mask_dom = (resi>=30) & (resi<=41)
    ax.plot(x[mask_dom], y[mask_dom], z[mask_dom], color='#FF7F0E', lw=2.4, alpha=0.95, zorder=5)
    if m100.any():
        ax.scatter(x[m100], y[m100], z[m100], color='red', s=140, alpha=1.0, zorder=10)
        ax.text(x[m100][0], y[m100][0], z[m100][0], ' D100', color='red')
    try:
        ax.text(x[0], y[0], z[0], ' N', color='#333333')
        ax.text(x[-1], y[-1], z[-1], ' C', color='#333333')
        xm = np.mean(x[mask_dom]); ym = np.mean(y[mask_dom]); zm = np.mean(z[mask_dom])
        ax.text(xm, ym, zm, ' CDK8-binding (30–41)', color='#FF7F0E')
    except Exception:
        pass
    equal_aspect_3d(ax, x, y, z)
    stylize(ax)
    ax.set_title('AlphaFold (Cα) with pLDDT, CDK8-binding and D100')
    plt.tight_layout()
    p = out/'structure_calpha_plddt.png'
    plt.savefig(p, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(p.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(p.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()

    # Front view aligned to D100
    if m100.any():
        idx100 = int(np.where(m100)[0][0])
        xr, yr, zr = rotate_to_face(x, y, z, idx100)
        fig = plt.figure(figsize=(6.2,5.5))
        ax = fig.add_subplot(111, projection='3d')
        ax.plot(xr, yr, zr, color='lightgray', lw=0.6, alpha=0.6)
        sc = ax.scatter(xr, yr, zr, c=pln, cmap='viridis', s=10, alpha=0.95)
        if m100.any():
            ax.scatter(xr[idx100], yr[idx100], zr[idx100], color='red', s=160, alpha=1.0)
            ax.text(xr[idx100], yr[idx100], zr[idx100], ' D100', color='red')
        equal_aspect_3d(ax, xr, yr, zr)
        stylize(ax)
        ax.set_title('Front view aligned to D100')
        pf = out/'structure_calpha_plddt_front.png'
        plt.savefig(pf, dpi=300, bbox_inches='tight')
        try:
            plt.savefig(pf.with_suffix('.svg'), bbox_inches='tight')
            plt.savefig(pf.with_suffix('.pdf'), bbox_inches='tight')
        except Exception:
            pass
        plt.close()

    # Zoom 80–120
    mask_local = (resi>=80) & (resi<=120)
    fig = plt.figure(figsize=(6.2,5.5))
    ax = fig.add_subplot(111, projection='3d')
    ax.plot(x[mask_local], y[mask_local], z[mask_local], color='#6baed6', lw=2.4, alpha=0.95)
    if m100.any():
        ax.scatter(x[m100], y[m100], z[m100], color='red', s=200, alpha=1.0)
        ax.text(x[m100][0], y[m100][0], z[m100][0], ' D100', color='red')
    equal_aspect_3d(ax, x[mask_local], y[mask_local], z[mask_local])
    stylize(ax)
    ax.set_title('Zoom: residues 80–120 with D100')
    pz = out/'structure_calpha_zoom80_120.png'
    plt.savefig(pz, dpi=300, bbox_inches='tight')
    try:
        plt.savefig(pz.with_suffix('.svg'), bbox_inches='tight')
        plt.savefig(pz.with_suffix('.pdf'), bbox_inches='tight')
    except Exception:
        pass
    plt.close()

    # Neighborhood within multiple radii
    if m100.any():
        idx100 = int(np.where(m100)[0][0])
        xyz = np.vstack([x, y, z]).T
        d = np.sqrt(np.sum((xyz - xyz[idx100])**2, axis=1))
        radii = [8.0, 10.0, 12.0]
        for radius in radii:
            neigh = d <= radius
            fig = plt.figure(figsize=(6.7,5.5))
            ax = fig.add_subplot(111, projection='3d')
            # background chain and far atoms
            ax.plot(x, y, z, color='lightgray', lw=0.5, alpha=0.6)
            ax.scatter(x[~neigh], y[~neigh], z[~neigh], color='#d9d9d9', s=6, alpha=0.45)
            # neighbors with distance gradient color (closer -> darker)
            dn = d[neigh]
            # avoid zero division
            denom = max(radius, 1e-6)
            norm = 1.0 - np.clip(dn/denom, 0, 1)
            colors = cm.YlOrRd(0.25 + 0.75*norm)
            ax.scatter(x[neigh], y[neigh], z[neigh], c=colors, s=22, alpha=0.98, label=f'Neighbors ≤ {radius:.0f} Å (Cα)')
            # D100 marker
            ax.scatter(x[idx100], y[idx100], z[idx100], color='red', s=240, alpha=1.0, label='D100')
            # annotate top-k closest neighbors (excluding D100)
            try:
                idxs = np.where(neigh)[0]
                # exclude D100 index
                idxs = idxs[idxs != idx100]
                # sort by distance ascending
                order = np.argsort(d[idxs])
                topk = idxs[order][:5]
                for j in topk:
                    ax.text(x[j], y[j], z[j], f' {int(resi[j])}', color='#333333', fontsize=8)
            except Exception:
                pass
            equal_aspect_3d(ax, x, y, z)
            stylize(ax)
            ax.set_title(f'D100 local neighborhood (Cα ≤ {radius:.0f} Å)')
            plt.legend(frameon=False, loc='upper left')
            pn = out/f'structure_neighbors_d100_r{int(radius)}.png'
            plt.savefig(pn, dpi=300, bbox_inches='tight')
            try:
                plt.savefig(pn.with_suffix('.svg'), bbox_inches='tight')
                plt.savefig(pn.with_suffix('.pdf'), bbox_inches='tight')
            except Exception:
                pass
            plt.close()

    print('Enhanced structure panels written to', out)


if __name__ == '__main__':
    main()
