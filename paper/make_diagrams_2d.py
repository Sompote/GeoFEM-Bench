"""Figure 2 of the manuscript: symbolic 2D sketches of representative GeoFEM-Bench problems (fig_problems.pdf).
Standard drafting symbols throughout: hatched soil, cross-hatched rock, hatched fixed base, rollers, the water-table
triangle, red loads and dark structures. Not to scale."""
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Polygon, Rectangle  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.family": "serif", "font.size": 7, "pdf.fonttype": 42, "hatch.linewidth": 0.35})
INK, LOAD, WATER, STRUCT = "#222222", "#b8402d", "#2f6fae", "#4a4a4a"
SOIL, SOFT, ROCK = "#f3ead8", "#e7d6b3", "#d9d6d0"


def soil(ax, xy, w, h, fc=SOIL, hatch="////", z=1):
    ax.add_patch(Rectangle(xy, w, h, fc=fc, ec="none", hatch=hatch, lw=0, zorder=z))
    ax.add_patch(Rectangle(xy, w, h, fc="none", ec=INK, lw=0.6, zorder=z + 0.1))


def poly(ax, pts, fc=SOIL, hatch="////", z=1):
    ax.add_patch(Polygon(pts, fc=fc, ec="none", hatch=hatch, lw=0, zorder=z))
    ax.add_patch(Polygon(pts, fc="none", ec=INK, lw=0.6, zorder=z + 0.1))


def fixed(ax, x0, x1, y):
    ax.plot([x0, x1], [y, y], color=INK, lw=1.1, zorder=5)
    n = max(2, int((x1 - x0) / 0.35))
    for i in range(n + 1):
        x = x0 + (x1 - x0) * i / n
        ax.plot([x, x - 0.22], [y, y - 0.22], color=INK, lw=0.5, zorder=5)


def rollers_v(ax, x, y0, y1, side):
    dx = -0.17 if side == "l" else 0.17
    for k in range(3):
        ax.add_patch(Circle((x + dx, y0 + (y1 - y0) * (k + 0.5) / 3), 0.14, fc="white", ec=INK, lw=0.5, zorder=6))
    ax.plot([x + 2 * dx, x + 2 * dx], [y0, y1], color=INK, lw=0.6, zorder=6)


def udl(ax, x0, x1, y, h=0.65, n=7, c=LOAD, label=None):
    for i in range(n):
        x = x0 + (x1 - x0) * i / (n - 1)
        ax.annotate("", xy=(x, y), xytext=(x, y + h), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=c, mutation_scale=6), zorder=7)
    ax.plot([x0, x1], [y + h, y + h], color=c, lw=0.8, zorder=7)
    if label:
        ax.text((x0 + x1) / 2, y + h + 0.15, label, ha="center", va="bottom", color=c, fontsize=6.4)


def force(ax, x0, y0, x1, y1, label=None, off=(0.15, 0.1), c=LOAD, lw=1.2):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", lw=lw, color=c, mutation_scale=8), zorder=8)
    if label:
        ax.text(x0 + off[0], y0 + off[1], label, color=c, fontsize=7)


def wt(ax, x, y):
    ax.add_patch(Polygon([(x - 0.2, y + 0.3), (x + 0.2, y + 0.3), (x, y)], fc="white", ec=WATER, lw=0.7, zorder=8))
    for k, w in enumerate((0.3, 0.2, 0.1)):
        ax.plot([x - w, x + w], [y - 0.1 - 0.1 * k] * 2, color=WATER, lw=0.6, zorder=8)


def dim(ax, x0, y0, x1, y1, t, off=(0, 0), fs=6.4):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="<|-|>", lw=0.45, color=INK, mutation_scale=5, shrinkA=0, shrinkB=0), zorder=8)
    if t:
        ax.text((x0 + x1) / 2 + off[0], (y0 + y1) / 2 + off[1], t, ha="center", va="center", fontsize=fs, zorder=9, bbox=dict(fc="white", ec="none", pad=0.4))


def drained(ax, x0, y0, x1, y1):
    ax.plot([x0, x1], [y0, y1], color=WATER, lw=2.2, solid_capstyle="butt", zorder=6)


def spring(ax, x0, x1, y):
    n = 8; xs = [x0 + (x1 - x0) * i / n for i in range(n + 1)]
    ax.plot(xs, [y + (0.13 if i % 2 else -0.13) if 0 < i < n else y for i in range(n + 1)], color=INK, lw=0.5, zorder=5)
    ax.plot([x1, x1], [y - 0.2, y + 0.2], color=INK, lw=0.9)


fig, axs = plt.subplots(2, 5, figsize=(7.2, 4.0))
for a in axs.flat:
    a.set_aspect("equal"); a.axis("off"); a.set_xlim(-5, 5); a.set_ylim(-5.5, 3.0)


def title(a, t):
    a.text(-5, 3.0, t, fontsize=7.3, va="top", weight="bold")


# (a) strip footing, Prandtl mechanism
a = axs[0, 0]; title(a, "(a) Strip footing")
soil(a, (-4.8, -4.6), 9.6, 4.6)
a.add_patch(Rectangle((-1, 0), 2, 0.4, fc=STRUCT, ec=INK, lw=0.6, zorder=6))
force(a, 0, 2.1, 0, 0.42, "V", (0.18, -0.4)); force(a, 2.5, 0.2, 1.02, 0.2, "H", (0.0, 0.15))
for s in (1, -1):
    arc = [(s * 1 + 1.414 * math.cos(math.radians(t)) * (1 if s > 0 else -1), 1.414 * math.sin(math.radians(t))) for t in range(-135, -44, 5)]
    a.plot([p[0] for p in arc], [p[1] for p in arc], color=LOAD, lw=0.7, ls="--", zorder=7)
    a.plot([s * 2.0, s * 3.0], [-1.0, 0.0], color=LOAD, lw=0.7, ls="--", zorder=7)
a.plot([-1, 0, 1], [0, -1.0, 0], color=LOAD, lw=0.7, ls="--", zorder=7)
a.text(-1.2, 0.75, "B", ha="right", fontsize=6.6)
fixed(a, -4.8, 4.8, -4.6)
a.text(0, -3.4, "$c_u$ or $c'$, $\\phi'$, $\\gamma$", ha="center", fontsize=6.5, bbox=dict(fc="white", ec="none", pad=0.6), zorder=9)

# (b) circular tunnel
a = axs[0, 1]; title(a, "(b) Circular tunnel")
soil(a, (-3.9, -4.9), 7.8, 6.5)
a.add_patch(Circle((0, -1.65), 2.5, fc=SOFT, ec="none", hatch="....", zorder=3))
a.add_patch(Circle((0, -1.65), 2.5, fc="none", ec=LOAD, lw=0.7, ls="--", zorder=3.5))
a.add_patch(Circle((0, -1.65), 1.2, fc="white", ec=INK, lw=0.8, zorder=4))
for ang in range(0, 360, 45):
    t = math.radians(ang)
    a.annotate("", xy=(1.2 * math.cos(t), -1.65 + 1.2 * math.sin(t)), xytext=(0.62 * math.cos(t), -1.65 + 0.62 * math.sin(t)),
               arrowprops=dict(arrowstyle="<|-", lw=0.5, color=LOAD, mutation_scale=5), zorder=5)
a.text(0, -1.65, "$p_i$", ha="center", va="center", fontsize=6.4, color=LOAD, zorder=6)
for s in (-1, 1):
    force(a, s * 4.95, -1.65, s * 3.95, -1.65, c=INK, lw=0.9)
force(a, 0, 2.45, 0, 1.68, c=INK, lw=0.9); force(a, 0, -5.7, 0, -4.95, c=INK, lw=0.9)
a.text(4.0, -1.15, "$\\sigma_h$", fontsize=6.6); a.text(0.25, 1.95, "$\\sigma_v$", fontsize=6.6)
a.text(1.85, -4.2, "$R_0$", fontsize=6.6, color=LOAD, zorder=7, bbox=dict(fc="white", ec="none", pad=0.3))

# (c) Terzaghi column and Mandel specimen
a = axs[0, 2]; title(a, "(c) Consolidation")
soil(a, (-4.2, -4.4), 2.2, 4.4, fc=SOFT, hatch="----")
fixed(a, -4.6, -1.6, -4.4); rollers_v(a, -4.2, -4.4, 0, "l"); rollers_v(a, -2.0, -4.4, 0, "r")
drained(a, -4.2, 0, -2.0, 0); udl(a, -4.15, -2.05, 0.05, n=4, label="q")
a.text(-3.1, -5.15, "Terzaghi", ha="center", fontsize=6.4)
soil(a, (0.6, -3.3), 3.6, 2.6, fc=SOFT, hatch="----")
a.add_patch(Rectangle((0.4, -0.7), 4.0, 0.3, fc=STRUCT, ec=INK, lw=0.5, zorder=6))
a.add_patch(Rectangle((0.4, -3.6), 4.0, 0.3, fc=STRUCT, ec=INK, lw=0.5, zorder=6))
fixed(a, 0.4, 4.4, -3.6)
drained(a, 0.6, -3.3, 0.6, -0.7); drained(a, 4.2, -3.3, 4.2, -0.7)
force(a, 2.4, 1.0, 2.4, -0.38, "2F", (0.18, -0.4))
a.text(2.4, -5.15, "Mandel", ha="center", fontsize=6.4)
a.plot([0.5, 1.1], [2.05, 2.05], color=WATER, lw=2.2); a.text(1.3, 2.05, "drained", color=WATER, fontsize=6.2, va="center")

# (d) drain unit cell
a = axs[0, 3]; title(a, "(d) Drain unit cell")
soil(a, (-3.2, -4.4), 6.4, 4.4, fc=SOFT, hatch="----")
a.add_patch(Rectangle((-0.95, -4.4), 1.9, 4.4, fc="#d6c39c", ec=INK, lw=0.4, ls=":", zorder=2))
a.add_patch(Rectangle((-0.22, -4.4), 0.44, 4.4, fc=WATER, ec=INK, lw=0.5, zorder=3))
fixed(a, -3.4, 3.4, -4.4)
udl(a, -3.1, 3.1, 0.0, n=7, label="q, rigid plate")
for y in (-3.5, -2.2, -0.9):
    for s in (-1, 1):
        a.annotate("", xy=(s * 0.3, y), xytext=(s * 2.7, y), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=WATER, mutation_scale=5), zorder=4)
dim(a, -3.2, -5.05, 3.2, -5.05, "$d_e$")
a.text(-0.6, 1.95, "", fontsize=6)
a.text(-3.45, -2.2, "$d_w$", fontsize=6.4, color=WATER, ha="right"); a.text(3.45, -2.2, "$d_s$", fontsize=6.4)

# (e) sheet pile
a = axs[0, 4]; title(a, "(e) Sheet pile")
soil(a, (-4.8, -4.2), 9.6, 4.2)
fixed(a, -4.8, 4.8, -4.2)
a.add_patch(Rectangle((-4.8, 0), 4.67, 1.4, fc="#dbe8f5", ec="none", zorder=1)); a.add_patch(Rectangle((0.13, 0), 4.67, 0.4, fc="#dbe8f5", ec="none", zorder=1))
wt(a, -3.0, 1.4); wt(a, 3.0, 0.4)
a.add_patch(Rectangle((-0.13, -2.5), 0.26, 4.4, fc=STRUCT, ec=INK, lw=0.5, zorder=6))
for rr in (0.9, 1.6, 2.3):
    th = [math.pi * i / 30 for i in range(31)]
    a.plot([-rr * math.cos(t) for t in th], [-2.5 - rr * math.sin(t) * 0.62 for t in th], color=WATER, lw=0.7, zorder=5)
a.annotate("", xy=(2.45, -2.3), xytext=(2.25, -1.8), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=WATER, mutation_scale=5), zorder=6)
dim(a, -1.2, 0, -1.2, 1.4, "$\\Delta h$", (-0.6, 0)); dim(a, 0.7, 0, 0.7, -2.5, "$s$", (0.35, 0)); dim(a, 4.1, 0, 4.1, -4.2, "$T$", (0.4, 0))

# (f) infinite slope
a = axs[1, 0]; title(a, "(f) Infinite slope")
b = math.radians(25); L = 4.8; cx, cy = 0.0, -0.9
ux, uy = math.cos(b), -math.sin(b); nx, ny = math.sin(b), math.cos(b); H = 1.6
P1 = (cx - L * ux, cy - L * uy); P2 = (cx + L * ux, cy + L * uy)
B1 = (P1[0] - H * nx, P1[1] - H * ny); B2 = (P2[0] - H * nx, P2[1] - H * ny)
poly(a, [P1, P2, B2, B1])
R1 = (B1[0] - 0.7 * nx, B1[1] - 0.7 * ny); R2 = (B2[0] - 0.7 * nx, B2[1] - 0.7 * ny)
poly(a, [B1, B2, R2, R1], fc=ROCK, hatch="xxxx")
a.plot([B1[0], B2[0]], [B1[1], B2[1]], color=LOAD, lw=1.1, ls="--", zorder=7)
for P, Q in ((P1, B1), (P2, B2)):
    a.plot([P[0], Q[0]], [P[1], Q[1]], color=INK, lw=0.9, ls=(0, (2, 1.5)), zorder=7)
a.text(P1[0] + 0.1, P1[1] + 0.4, "periodic sides", fontsize=6.0)
a.plot([P2[0] - 2.2, P2[0]], [P2[1], P2[1]], color=INK, lw=0.4)
arc = [(P2[0] - 1.7 * math.cos(math.radians(t)), P2[1] + 1.7 * math.sin(math.radians(t))) for t in range(0, 26)]
a.plot([p[0] for p in arc], [p[1] for p in arc], color=INK, lw=0.4); a.text(P2[0] - 2.25, P2[1] + 0.25, "$\\beta$", fontsize=6.6)
a.text(-4.8, -5.3, "$F$: $c'/F$, $\\tan\\phi'/F$ until slip", fontsize=6.1, color=LOAD)

# (g) layered column on rock
a = axs[1, 1]; title(a, "(g) Site response")
soil(a, (-1.1, -1.8), 2.2, 1.8, fc=SOFT, hatch="----"); soil(a, (-1.1, -3.6), 2.2, 1.8)
soil(a, (-1.1, -4.6), 2.2, 1.0, fc=ROCK, hatch="xxxx")
rollers_v(a, -1.1, -3.6, 0, "l"); rollers_v(a, 1.1, -3.6, 0, "r")
ys = [-3.6 + 0.12 * i for i in range(31)]
a.plot([1.1 + 1.1 * math.sin(math.pi / 2 * (y + 3.6) / 3.6) for y in ys], ys, color=WATER, lw=0.8, ls="--", zorder=7)
a.text(1.5, 0.3, "mode 1", fontsize=6.0, color=WATER)
a.text(-1.7, -0.9, "$V_{s1}$, $\\rho_1$", fontsize=6.4, ha="right"); a.text(-1.7, -2.7, "$V_{s2}$, $\\rho_2$", fontsize=6.4, ha="right")
a.text(-1.7, -4.1, "rock", fontsize=6.4, ha="right")
xs = [-1.0 + 0.066 * i for i in range(31)]
a.plot(xs, [-5.05 + 0.22 * math.sin(10 * (x + 1.0)) for x in xs], color=LOAD, lw=0.9)
a.text(1.4, -5.15, "$\\ddot u_g(t)$", fontsize=6.6, color=LOAD)

# (h) pile on Winkler springs
a = axs[1, 2]; title(a, "(h) Pile on springs")
a.plot([-4.0, 4.0], [0, 0], color=INK, lw=0.6)
for x in [-4.0 + 0.35 * i for i in range(23)]:
    if abs(x) > 0.3:
        a.plot([x, x - 0.2], [0, -0.2], color=INK, lw=0.35)
a.add_patch(Rectangle((-0.16, -4.8), 0.32, 5.5, fc=STRUCT, ec=INK, lw=0.5, zorder=6))
for y in [-0.8 - 0.8 * i for i in range(5)]:
    spring(a, 0.16, 1.9, y); spring(a, -0.16, -1.9, y)
force(a, 2.3, 0.45, 0.2, 0.45, "H", (0.1, 0.12))
zz = [i * 0.2 for i in range(26)]
a.plot([0.95 * math.exp(-0.55 * z) * math.cos(0.55 * z) for z in zz], [0.45 - z for z in zz], color=LOAD, lw=0.7, ls="--", zorder=7)
a.text(2.2, -2.4, "$k$", fontsize=6.8); a.text(-0.55, -5.35, "$EI$", fontsize=6.5)

# (i) excavation
a = axs[1, 3]; title(a, "(i) Excavation")
for (y0, h, fc, ht) in [(-1.2, 1.2, SOIL, "////"), (-2.8, 1.6, SOFT, "----"), (-4.8, 2.0, SOIL, "////")]:
    soil(a, (-4.8, y0), 9.6, h, fc=fc, hatch=ht)
fixed(a, -4.8, 4.8, -4.8)
a.add_patch(Rectangle((-1.75, -3.3), 3.5, 3.3, fc="white", ec="none", zorder=3))
for x in (-1.95, 1.75):
    a.add_patch(Rectangle((x, -4.3), 0.2, 4.3, fc=STRUCT, ec=INK, lw=0.4, zorder=5))
for y in (-0.15, -1.05, -2.0, -2.9):
    a.add_patch(Rectangle((-1.75, y), 3.5, 0.14, fc=STRUCT, ec=INK, lw=0.3, zorder=5))
ys = [-0.1 * i for i in range(44)]
a.plot([2.05 + 0.45 * math.sin(math.pi * (-y) / 4.3) for y in ys], ys, color=LOAD, lw=0.9, zorder=6)
wt(a, -3.4, -0.5)
a.text(2.65, -3.9, "$\\delta_h$", fontsize=6.6, color=LOAD)
dim(a, -2.45, 0, -2.45, -3.3, "21 m", (-0.6, 0), fs=6.0)

# (j) embankment with drains and vacuum
a = axs[1, 4]; title(a, "(j) Embankment")
soil(a, (-4.8, -4.6), 9.6, 4.6, fc=SOFT, hatch="----")
fixed(a, -4.8, 4.8, -4.6)
poly(a, [(-3.6, 0), (-2.0, 1.3), (2.0, 1.3), (3.6, 0)], fc=SOIL, hatch="....")
for k in (1, 2):
    a.plot([-3.6 + 1.6 * k / 3, 3.6 - 1.6 * k / 3], [1.3 * k / 3] * 2, color=INK, lw=0.35, zorder=3)
for x in [-2.4 + 0.6 * i for i in range(9)]:
    a.plot([x, x], [0, -2.9], color=WATER, lw=0.9, zorder=4)
a.plot([-3.3, 3.3], [0.03, 0.03], color=INK, lw=1.4, zorder=5)
th = [math.radians(t) for t in range(205, 336, 5)]
a.plot([3.4 * math.cos(t) - 0.4 for t in th], [2.6 * math.sin(t) + 0.6 for t in th], color=LOAD, lw=0.7, ls="--", zorder=6)
a.text(0, 1.55, "fill in lifts", ha="center", fontsize=6.0)
a.text(0, -3.75, "PVD + vacuum", ha="center", fontsize=6.0, color=WATER, bbox=dict(fc="white", ec="none", pad=0.3), zorder=7)

fig.tight_layout(pad=0.2, w_pad=0.4, h_pad=0.8)
fig.savefig(os.path.join(HERE, "fig_problems.pdf"), bbox_inches="tight")
if os.environ.get("PREVIEW"):
    fig.savefig(os.environ["PREVIEW"], dpi=220, bbox_inches="tight")
print("fig_problems.pdf")
