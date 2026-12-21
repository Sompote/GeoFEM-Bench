"""Create settlement-vs-height plot and summary tables from runs."""
import re, pickle, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def parse_cont2d(fn='cont2d_mcfill.log'):
    H = []; S = []
    if not os.path.exists(fn):
        return np.array(H), np.array(S)
    for line in open(fn):
        m = re.search(r'H=([\d.]+).*set=([\d.]+)', line)
        if m:
            h = float(m.group(1)); s = float(m.group(2))
            H.append(h); S.append(s)
        m = re.search(r'after consol H=([\d.]+) set=([\d.]+)', line)
        if m:
            H.append(float(m.group(1))); S.append(float(m.group(2)))
    if H:
        order = np.argsort(H)
        return np.array(H)[order], np.array(S)[order]
    return np.array(H), np.array(S)


def parse_cont_coarse(fn_log='run3d_coarse_mc.log', fn_cont='continue3d_coarse_mc.log'):
    pts = []
    if os.path.exists(fn_log):
        for line in open(fn_log):
            m = re.search(r'(plastic|consol)\s+\d+\s+H=([\d.]+)\s+set=([\d.]+)', line)
            if m:
                pts.append((float(m.group(2)), float(m.group(3))))
    if os.path.exists(fn_cont):
        for line in open(fn_cont):
            m = re.search(r'(?:lift\d+ H=|after consol H=)([\d.]+).*?set=([\d.]+)', line)
            if m:
                pts.append((float(m.group(1)), float(m.group(2))))
            else:
                m = re.search(r'after consol H=([\d.]+) set=([\d.]+)', line)
                if m:
                    pts.append((float(m.group(1)), float(m.group(2))))
    if pts:
        pts = sorted(pts)
        a = np.array(pts)
        return a[:, 0], a[:, 1]
    return np.array([]), np.array([])


def load_pkl_curve(fn):
    H = []; S = []
    if os.path.exists(fn):
        with open(fn, 'rb') as f:
            st = pickle.load(f)
        for r in st['res']:
            H.append(r['H']); S.append(r['settlement'])
    if H:
        a = np.array([H, S]).T
        a = a[np.argsort(a[:, 0])]
        return a[:, 0], a[:, 1]
    return np.array([]), np.array([])


def load_medium(fn='run3d_medium_mc_h4.pkl'):
    return load_pkl_curve(fn)


def main():
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    # 2D plane strain from existing run2d_results (elastic fill) if present
    if os.path.exists('run2d_results.pkl'):
        with open('run2d_results.pkl', 'rb') as f:
            res, failed, u, p = pickle.load(f)
        h2 = [r['H'] for r in res if r['stage'].startswith('consol')]
        s2 = [r['settlement'] for r in res if r['stage'].startswith('consol')]
        ax.plot(h2, s2, 's--', color='0.55', ms=4, lw=1,
                label='2D plane strain (elastic fill, earlier)')
    h, s = parse_cont2d()
    if len(h):
        ax.plot(h, s, 'o-', ms=3, lw=1.2, color='tab:blue',
                label='2D plane strain, MC fill (refined steps)')
    hc, sc = parse_cont_coarse()
    if len(hc):
        ax.plot(hc, sc, '^-', ms=3, lw=1.2, color='tab:orange',
                label='3D quarter, coarse mesh, MC fill')
    hm, sm = load_medium()
    if len(hm):
        ax.plot(hm, sm, 'D-', ms=4, lw=1.2, color='tab:green',
                label='3D quarter, medium mesh, MC fill')
    hcr, scr = load_pkl_curve('run3d_coarse_mc_h4_ref.pkl')
    if len(hcr):
        ax.plot(hcr, scr, 'v-', ms=4, lw=1.2, color='tab:red',
                label='3D quarter, coarse mesh, refined steps')
    ax.axvline(4.0, color='k', ls=':', lw=0.8)
    ax.set_xlabel('Fill height H (m)')
    ax.set_ylabel('Centreline surface settlement (m)')
    ax.set_title('Muar trial embankment: staged construction settlement')
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig('settlement_vs_height.png', dpi=200)
    # zoom pre-failure
    ax.set_xlim(0, 5.6)
    ax.set_ylim(0, 1.8)
    fig.tight_layout()
    fig.savefig('settlement_vs_height_zoom.png', dpi=200)


if __name__ == '__main__':
    main()
