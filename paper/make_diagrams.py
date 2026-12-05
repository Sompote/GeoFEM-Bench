"""Figure 2 of the manuscript: representative GeoFEM-Bench problems drawn in 3D (oblique projection): plane-strain
problems as extruded sections, the tunnel as a bored cylinder, the drain cell and the pile as vertical cylinders.
Standard symbols on the front faces (hatched soil, cross-hatched rock, water-table triangle, red loads). Not to scale.
The earlier 2D version is make_diagrams_2d.py."""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Ellipse, Polygon, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": "serif", "font.size": 7, "pdf.fonttype": 42, "hatch.linewidth": 0.35})
INK, LOAD, WATER, STRUCT = "#222222", "#b8402d", "#2f6fae", "#555555"
SOIL, SOFT, ROCK, WAT = "#f3ead8", "#e7d6b3", "#d9d6d0", "#cfe0f2"
CX, CY = 0.50, 0.36          # oblique projection of the depth axis z


def P(x, y, z=0.0):
    return (x + CX * z, y + CY * z)


def shade(hexc, f):
    c = [int(hexc[i:i + 2], 16) for i in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(max(0, min(255, int(v * f))) for v in c)


def prism(ax, sec, z0, z1, fc, hatch="////", zo=1, lw=0.6, front=True):
    """Extrude a CCW polygon section (x, y) from depth z0 to z1; draw the visible side faces, then the front."""
    n = len(sec)
    faces = []
    for i in range(n):
        (x0, y0), (x1, y1) = sec[i], sec[(i + 1) % n]
        nx, ny = (y1 - y0), -(x1 - x0)            # outward normal for a CCW polygon
        vis = nx * CX + ny * CY
        if vis > 1e-9:
            f = 1.12 if ny > abs(nx) * 0.3 else 0.8   # lit top, shaded sides
            faces.append(([P(x0, y0, z0), P(x1, y1, z0), P(x1, y1, z1), P(x0, y0, z1)], shade(fc, f)))
    for pts, c in faces:
        ax.add_patch(Polygon(pts, fc=c, ec=INK, lw=lw * 0.8, zorder=zo))
    if front:
        fp = [P(x, y, z0) for x, y in sec]
        ax.add_patch(Polygon(fp, fc=fc, ec="none", hatch=hatch, lw=0, zorder=zo + 0.05))
        ax.add_patch(Polygon(fp, fc="none", ec=INK, lw=lw, zorder=zo + 0.1))


def box(ax, x0, x1, y0, y1, z0, z1, fc, hatch="////", zo=1, lw=0.6):
    prism(ax, [(x0, y0), (x1, y0), (x1, y1), (x0, y1)], z0, z1, fc, hatch, zo, lw)


def vcyl(ax, xc, y0, y1, r, fc, zc=0.0, zo=2, hatch=None):
    """Vertical cylinder of radius r: axis at (xc, zc), from y0 to y1; ellipse semi-axes from the projection."""
    ex, ey = r * (1 + CX), r * CY * 2 * 0.9
    cx0, cy0 = P(xc, y0, zc); cx1, cy1 = P(xc, y1, zc)
    ax.add_patch(Rectangle((cx0 - ex, cy0), 2 * ex, cy1 - cy0, fc=fc, ec="none", hatch=hatch, zorder=zo))
    ax.add_patch(Ellipse((cx0, cy0), 2 * ex, 2 * ey, fc=fc, ec=INK, lw=0.5, zorder=zo - 0.05))
    ax.plot([cx0 - ex, cx1 - ex], [cy0, cy1], color=INK, lw=0.5, zorder=zo + 0.1)
    ax.plot([cx0 + ex, cx1 + ex], [cy0, cy1], color=INK, lw=0.5, zorder=zo + 0.1)
    ax.add_patch(Ellipse((cx1, cy1), 2 * ex, 2 * ey, fc=shade(fc, 1.1), ec=INK, lw=0.5, zorder=zo + 0.2))
    return ex, ey


def arrow(ax, p0, p1, c=LOAD, lw=1.1, ms=7, zo=9):
    ax.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="-|>", lw=lw, color=c, mutation_scale=ms), zorder=zo)


def line_load(ax, x0, x1, y, z0, z1, h=0.75, nx=5, nz=3, label=None):
    """Distributed load on a surface patch (x0..x1, z0..z1) at height y."""
    for i in range(nx):
        for k in range(nz):
            x = x0 + (x1 - x0) * i / max(1, nx - 1); z = z0 + (z1 - z0) * k / max(1, nz - 1)
            arrow(ax, P(x, y + h, z), P(x, y, z), lw=0.55, ms=5)
    pts = [P(x0, y + h, z0), P(x1, y + h, z0), P(x1, y + h, z1), P(x0, y + h, z1)]
    ax.add_patch(Polygon(pts, fc="none", ec=LOAD, lw=0.6, zorder=9))
    if label:
        xl, yl = P(x1, y + h, z1)
        ax.text(xl + 0.15, yl, label, color=LOAD, fontsize=6.6, va="center")


def wt(ax, x, y, z=0.0):
    px, py = P(x, y, z)
    ax.add_patch(Polygon([(px - 0.2, py + 0.3), (px + 0.2, py + 0.3), (px, py)], fc="white", ec=WATER, lw=0.7, zorder=10))
    for k, w in enumerate((0.3, 0.2, 0.1)):
        ax.plot([px - w, px + w], [py - 0.1 - 0.1 * k] * 2, color=WATER, lw=0.6, zorder=10)


def label(ax, xy, t, c=INK, fs=6.4, ha="center", bg=False, **kw):
    ax.text(xy[0], xy[1], t, color=c, fontsize=fs, ha=ha, va="center", zorder=12,
            bbox=dict(fc="white", ec="none", pad=0.3) if bg else None, **kw)


fig, axs = plt.subplots(2, 5, figsize=(7.2, 4.1))
for a in axs.flat:
    a.set_aspect("equal"); a.axis("off"); a.set_xlim(-5.2, 5.6); a.set_ylim(-5.3, 4.0)


def title(a, t):
    a.text(-5.2, 4.0, t, fontsize=7.3, va="top", weight="bold")


D = 3.0   # extrusion depth of plane-strain blocks

# (a) strip footing on a soil block, line load and Prandtl mechanism on the front face
a = axs[0, 0]; title(a, "(a) Strip footing")
box(a, -4.6, 3.6, -4.4, 0, 0, D, SOIL)
box(a, -1.0, 1.0, 0, 0.35, 0, D, STRUCT, hatch=None, zo=3)
for k in range(4):
    z = D * k / 3
    arrow(a, P(0, 2.0, z), P(0, 0.37, z), lw=0.9, ms=6)
a.add_patch(Polygon([P(0, 2.0, 0), P(0, 2.0, D)], closed=False, fill=False, ec=LOAD, lw=0.8, zorder=9))
arrow(a, P(2.6, 0.18, 0), P(1.02, 0.18, 0), lw=1.0)
label(a, P(-0.45, 1.6, 0), "V", LOAD, 7); label(a, (2.3, -0.3), "H", LOAD, 7)
for s in (1, -1):
    arc = [(s * 1 + s * 1.414 * math.cos(math.radians(t)), 1.414 * math.sin(math.radians(t))) for t in range(-135, -44, 5)]
    a.plot([p[0] for p in arc], [p[1] for p in arc], color=LOAD, lw=0.7, ls="--", zorder=8)
    a.plot([s * 2.0, s * 3.0], [-1.0, 0.0], color=LOAD, lw=0.7, ls="--", zorder=8)
a.plot([-1, 0, 1], [0, -1.0, 0], color=LOAD, lw=0.7, ls="--", zorder=8)
label(a, (-0.5, -3.2), "$c_u$ or $c'$, $\\phi'$, $\\gamma$", bg=True)

# (b) circular tunnel bored through a block
a = axs[0, 1]; title(a, "(b) Circular tunnel")
box(a, -3.6, 3.0, -4.6, 1.4, 0, D, SOIL)
cyc = (-0.3, -1.6); r = 1.15
bx, by = P(cyc[0], cyc[1], D)
a.add_patch(Circle((cyc[0], cyc[1]), 2.3, fc=SOFT, ec="none", hatch="....", zorder=2))
a.add_patch(Circle((cyc[0], cyc[1]), 2.3, fc="none", ec=LOAD, lw=0.7, ls="--", zorder=2.2))
a.add_patch(Circle(cyc, r, fc="#efefef", ec=INK, lw=0.8, zorder=3))
a.add_patch(Circle((cyc[0] + CX * D * 0.45, cyc[1] + CY * D * 0.45), r, fc="#c9c9c9", ec=INK, lw=0.4, zorder=3.1))
a.add_patch(Circle(cyc, r, fc="none", ec=INK, lw=0.8, zorder=3.2))
for ang in range(0, 360, 60):
    t = math.radians(ang)
    arrow(a, (cyc[0] + 0.55 * math.cos(t), cyc[1] + 0.55 * math.sin(t)), (cyc[0] + 1.12 * math.cos(t), cyc[1] + 1.12 * math.sin(t)), lw=0.5, ms=5, zo=4)
label(a, cyc, "$p_i$", LOAD)
for s in (-1, 1):
    x0 = -3.6 if s < 0 else 3.0 + CX * D / 2
    arrow(a, (x0 + s * 1.0, -1.6 + (0 if s < 0 else CY * D / 2)), (x0 + s * 0.08, -1.6 + (0 if s < 0 else CY * D / 2)), c=INK, lw=0.9)
for z in (0.6, 2.4):
    arrow(a, P(-0.3, 2.35, z), P(-0.3, 1.45, z), c=INK, lw=0.9)
label(a, (4.6, -0.6), "$\\sigma_h$"); label(a, P(1.0, 2.1, 1.5), "$\\sigma_v$", ha="left")
label(a, (1.5, -4.05), "$R_0$", LOAD, bg=True)

# (c) Terzaghi column and Mandel specimen
a = axs[0, 2]; title(a, "(c) Consolidation")
box(a, -4.6, -2.6, -4.4, 0, 0, 1.6, SOFT, hatch="----")
a.add_patch(Polygon([P(-4.6, 0, 0), P(-2.6, 0, 0), P(-2.6, 0, 1.6), P(-4.6, 0, 1.6)], fc=WATER, ec=INK, lw=0.4, alpha=0.7, zorder=5))
line_load(a, -4.5, -2.7, 0.0, 0.1, 1.5, h=0.7, nx=3, nz=2, label="q")
label(a, (-3.6, -4.95), "Terzaghi")
box(a, 0.0, 3.4, -3.2, -0.6, 0, D, SOFT, hatch="----", zo=2)
box(a, -0.2, 3.6, -0.6, -0.3, 0, D, STRUCT, hatch=None, zo=4)
box(a, -0.2, 3.6, -3.5, -3.2, 0, D, STRUCT, hatch=None, zo=1.5)
a.plot([0.0, 0.0], [-3.2, -0.6], color=WATER, lw=2.2, zorder=5)
a.add_patch(Polygon([P(3.4, -3.2, 0), P(3.4, -3.2, D), P(3.4, -0.6, D), P(3.4, -0.6, 0)], fc=WATER, ec=INK, lw=0.3, alpha=0.55, zorder=3))
for z in (0.5, 1.5, 2.5):
    arrow(a, P(1.7, 1.0, z), P(1.7, -0.28, z), lw=0.9, ms=6)
label(a, P(2.2, 0.6, 2.6), "2F", LOAD, 6.8, ha="left")
label(a, (1.7, -4.95), "Mandel")
a.add_patch(Rectangle((1.6, 2.3), 0.55, 0.22, fc=WATER, ec="none")); label(a, (2.3, 2.41), "drained", WATER, 6.0, ha="left")

# (d) drain unit cell as a cylinder with the drain and the smear zone
a = axs[0, 3]; title(a, "(d) Drain unit cell")
ex, ey = vcyl(a, 0, -4.3, 0, 2.6, SOFT, zo=2, hatch="----")
vcyl(a, 0, -4.3, 0.02, 0.75, "#d6c39c", zo=3)
vcyl(a, 0, -4.3, 0.06, 0.22, WATER, zo=4)
for y in (-3.4, -2.2, -1.0):
    for s in (-1, 1):
        arrow(a, (s * 2.9, y), (s * 1.05, y), c=WATER, lw=0.6, ms=5, zo=6)
for x in (-2.0, -1.0, 1.0, 2.0):
    arrow(a, (x, 1.0), (x, 0.05), lw=0.6, ms=5, zo=6)
a.plot([-2.0, 2.0], [1.0, 1.0], color=LOAD, lw=0.7, zorder=6); label(a, (2.6, 1.05), "q", LOAD, ha="left")
a.annotate("", xy=(ex, -4.85), xytext=(-ex, -4.85), arrowprops=dict(arrowstyle="<|-|>", lw=0.45, color=INK, mutation_scale=5)); label(a, (0, -4.85), "$d_e$", bg=True)
label(a, (-0.2, 2.0), "$d_w$, smear $d_s$", WATER, 6.0)

# (e) sheet pile in a permeable layer
a = axs[0, 4]; title(a, "(e) Sheet pile")
box(a, -4.6, 3.4, -4.2, 0, 0, D, SOIL)
box(a, -4.6, -0.1, 0, 1.3, 0, D, WAT, hatch=None, zo=2)
box(a, 0.1, 3.4, 0, 0.35, 0, D, WAT, hatch=None, zo=2)
box(a, -0.1, 0.1, -2.5, 2.0, 0, D, STRUCT, hatch=None, zo=3)
wt(a, -2.8, 1.3, 1.5); wt(a, 2.0, 0.35, 1.5)
for rr in (0.9, 1.6, 2.3):
    th = [math.pi * i / 30 for i in range(31)]
    a.plot([-rr * math.cos(t) for t in th], [-2.5 - rr * math.sin(t) * 0.6 for t in th], color=WATER, lw=0.7, zorder=5)
arrow(a, (2.2, -1.9), (2.45, -2.35), c=WATER, lw=0.6, ms=5)
label(a, (-1.2, 0.65), "$\\Delta h$", bg=True); label(a, (0.55, -1.25), "$s$", bg=True); label(a, (4.4, -2.0), "$T$")

# (f) infinite slope: inclined slab extruded, periodic sides
a = axs[1, 0]; title(a, "(f) Infinite slope")
b = math.radians(25); L = 4.2; c0 = (-0.6, -1.0)
ux, uy = math.cos(b), -math.sin(b); nx, ny = math.sin(b), math.cos(b); H = 1.5; Hr = 0.6
P1 = (c0[0] - L * ux, c0[1] - L * uy); P2 = (c0[0] + L * ux, c0[1] + L * uy)
B1 = (P1[0] - H * nx, P1[1] - H * ny); B2 = (P2[0] - H * nx, P2[1] - H * ny)
R1 = (B1[0] - Hr * nx, B1[1] - Hr * ny); R2 = (B2[0] - Hr * nx, B2[1] - Hr * ny)
prism(a, [R1, R2, B2, B1], 0, D, ROCK, hatch="xxxx", zo=1)
prism(a, [B1, B2, P2, P1], 0, D, SOIL, zo=2)
a.plot([B1[0], B2[0]], [B1[1], B2[1]], color=LOAD, lw=1.2, ls="--", zorder=4)
for Q in (P1, B1):
    pass
label(a, (P1[0] + 1.6, P1[1] + 1.6), "periodic sides", fs=6.0)
a.plot([P2[0], P2[0] - 1.8], [P2[1], P2[1]], color=INK, lw=0.4, zorder=5)
arc = [(P2[0] - 1.5 * math.cos(math.radians(t)), P2[1] + 1.5 * math.sin(math.radians(t))) for t in range(0, 26)]
a.plot([p[0] for p in arc], [p[1] for p in arc], color=INK, lw=0.4, zorder=5); label(a, (P2[0] - 1.95, P2[1] + 0.3), "$\\beta$")
label(a, (-0.5, -4.9), "slip at the base: $c'/F$, $\\tan\\phi'/F$", LOAD, 6.0)

# (g) layered soil column on rock
a = axs[1, 1]; title(a, "(g) Site response")
box(a, -1.0, 1.0, -4.6, -3.6, 0, 1.5, ROCK, hatch="xxxx", zo=1)
box(a, -1.0, 1.0, -3.6, -1.8, 0, 1.5, SOIL, zo=2)
box(a, -1.0, 1.0, -1.8, 0.0, 0, 1.5, SOFT, hatch="----", zo=3)
ys = [-3.6 + 0.12 * i for i in range(31)]
a.plot([2.0 + 1.1 * math.sin(math.pi / 2 * (y + 3.6) / 3.6) for y in ys], [y + 0.3 for y in ys], color=WATER, lw=0.8, ls="--", zorder=7)
label(a, (3.2, 1.0), "mode 1", WATER, 6.0)
label(a, (-1.6, -0.9), "$V_{s1}$, $\\rho_1$", ha="right"); label(a, (-1.6, -2.7), "$V_{s2}$, $\\rho_2$", ha="right"); label(a, (-1.6, -4.1), "rock", ha="right")
xs = [-1.0 + 0.066 * i for i in range(31)]
a.plot(xs, [-5.0 + 0.22 * math.sin(10 * (x + 1.0)) for x in xs], color=LOAD, lw=0.9)
label(a, (1.6, -5.0), "$\\ddot u_g(t)$", LOAD, 6.6, ha="left")
label(a, (2.3, -3.0), "tied sides", fs=6.0, ha="left")

# (h) pile on Winkler springs, ground as a plane
a = axs[1, 2]; title(a, "(h) Pile on springs")
gp = [P(-3.6, 0, 0), P(3.0, 0, 0), P(3.0, 0, D), P(-3.6, 0, D)]
a.add_patch(Polygon(gp, fc=shade(SOIL, 1.05), ec=INK, lw=0.5, zorder=1))
vcyl(a, 0, -4.8, 0.7, 0.2, STRUCT, zc=D / 2, zo=4)
pc = P(0, 0, D / 2)


def spring(ax, x0, x1, y):
    n = 8; xs = [x0 + (x1 - x0) * i / n for i in range(n + 1)]
    ax.plot(xs, [y + (0.13 if i % 2 else -0.13) if 0 < i < n else y for i in range(n + 1)], color=INK, lw=0.5, zorder=5)
    ax.plot([x1, x1], [y - 0.2, y + 0.2], color=INK, lw=0.9, zorder=5)


for k in range(5):
    y = pc[1] - 0.8 - 0.8 * k
    spring(a, pc[0] + 0.3, pc[0] + 2.0, y); spring(a, pc[0] - 0.3, pc[0] - 2.0, y)
arrow(a, (pc[0] + 2.2, pc[1] + 0.45), (pc[0] + 0.3, pc[1] + 0.45), lw=1.1)
label(a, (pc[0] + 2.4, pc[1] + 0.75), "H", LOAD, 7)
zz = [i * 0.2 for i in range(26)]
a.plot([pc[0] + 0.9 * math.exp(-0.55 * z) * math.cos(0.55 * z) for z in zz], [pc[1] + 0.45 - z for z in zz], color=LOAD, lw=0.7, ls="--", zorder=7)
label(a, (pc[0] + 2.4, pc[1] - 2.4), "$k$", fs=6.8); label(a, (pc[0] - 0.6, pc[1] - 5.2), "$EI$")

# (i) top-down excavation: layered block with the pit, walls and slabs
a = axs[1, 3]; title(a, "(i) Excavation")
W = 1.8
layers = [(-4.6, -2.8, SOIL, "////"), (-2.8, -1.2, SOFT, "----"), (-1.2, 0.0, SOIL, "////")]
for (y0, y1, fc, ht) in layers:
    prism(a, [(-4.4, y0), (4.0, y0), (4.0, y1), (W + 0.2, y1), (W + 0.2, max(y0, -3.3)), (-W - 0.2, max(y0, -3.3)), (-W - 0.2, y1), (-4.4, y1)]
          if y1 > -3.3 else [(-4.4, y0), (4.0, y0), (4.0, y1), (-4.4, y1)], 0, D, fc, ht, zo=1 + 0.1 * layers.index((y0, y1, fc, ht)))
box(a, -W - 0.2, -W, -4.2, 0, 0, D, STRUCT, hatch=None, zo=3)
box(a, W, W + 0.2, -4.2, 0, 0, D, STRUCT, hatch=None, zo=3)
for y in (-0.15, -1.05, -2.0, -2.9):
    box(a, -W, W, y, y + 0.13, 0, D, STRUCT, hatch=None, zo=3.5, lw=0.4)
ys = [-0.1 * i for i in range(43)]
a.plot([W + 0.25 + 0.45 * math.sin(math.pi * (-y) / 4.2) for y in ys], ys, color=LOAD, lw=0.9, zorder=6)
wt(a, -3.5, -0.5)
label(a, (W + 0.9, -3.8), "$\\delta_h$", LOAD)
label(a, (-3.0, -2.0), "21 m", bg=True, fs=6.0)

# (j) embankment with drains and vacuum, extruded
a = axs[1, 4]; title(a, "(j) Embankment")
box(a, -4.6, 3.4, -4.4, 0, 0, D, SOFT, hatch="----", zo=1)
prism(a, [(-3.4, 0), (3.0, 0), (1.8, 1.2), (-2.2, 1.2)], 0, D, SOIL, hatch="....", zo=2)
for x in [-2.6 + 0.6 * i for i in range(10)]:
    a.plot([x, x], [-0.02, -2.8], color=WATER, lw=0.9, zorder=3)
for x in (-2.0, -0.8, 0.4, 1.6):
    for z in (1.0, 2.0):
        p0 = P(x, 1.2 + 0.0, z)
th = [math.radians(t) for t in range(205, 336, 5)]
a.plot([3.2 * math.cos(t) - 0.2 for t in th], [2.5 * math.sin(t) + 0.6 for t in th], color=LOAD, lw=0.7, ls="--", zorder=4)
label(a, P(-0.2, 1.75, 1.5), "fill in lifts", fs=6.0)
label(a, (-0.6, -3.6), "PVD + vacuum", WATER, 6.0, bg=True)

fig.tight_layout(pad=0.2, w_pad=0.3, h_pad=0.7)
fig.savefig(os.path.join(HERE, "fig_problems.pdf"), bbox_inches="tight")
if os.environ.get("PREVIEW"):
    fig.savefig(os.environ["PREVIEW"], dpi=220, bbox_inches="tight")
print("fig_problems.pdf")
