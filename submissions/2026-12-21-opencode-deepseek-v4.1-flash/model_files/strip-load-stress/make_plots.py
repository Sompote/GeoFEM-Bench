#!/usr/bin/env python
"""Post-process the finest representative FEM run and make plots."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

from skfem import (
    MeshTri, Basis, ElementTriP2, ElementVector, FacetBasis,
    LinearForm, asm, condense, solve,
)
from skfem.models.elasticity import linear_elasticity, lame_parameters
from solve_strip import make_mesh, graded_coords

E, nu, p, a = 20000.0, 0.3, 100.0, 1.0
Lx, Ly, h = 160.0, 120.0, 0.0625

mesh, xs, ys = make_mesh(Lx, Ly, h, 1.15)
basis = Basis(mesh, ElementVector(ElementTriP2()))
lam, mu = lame_parameters(E, nu)
K = asm(linear_elasticity(lam, mu), basis)

load_facets = mesh.facets_satisfying(
    lambda x: np.isclose(x[1], 0.0, atol=1e-9) & (np.abs(x[0]) <= a + 1e-9)
)
fb = FacetBasis(mesh, ElementVector(ElementTriP2()), facets=load_facets)

@LinearForm
def traction(v, w):
    return p * v[1]

f = asm(traction, fb)

def comp_dofs(view, comp):
    out = []
    for group in (view.nodal, view.facet, view.edge, view.interior):
        if comp in group:
            out.append(np.asarray(group[comp]).ravel())
    return np.concatenate(out) if out else np.array([], dtype=np.int64)

bottom_view = basis.get_dofs(mesh.facets_satisfying(
    lambda x: np.isclose(x[1], Ly, atol=1e-9), boundaries_only=True))
side_view = basis.get_dofs(mesh.facets_satisfying(
    lambda x: np.isclose(np.abs(x[0]), Lx, atol=1e-9), boundaries_only=True))
D = np.unique(np.concatenate([bottom_view.all(), comp_dofs(side_view, "u^1")]))
u = solve(*condense(K, f, D=D))

# nodal stress recovery at triangle vertices
quad_pts = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
quad_w = np.ones(3) / 3.0
vbasis = Basis(mesh, ElementVector(ElementTriP2()), quadrature=(quad_pts, quad_w))
grad = vbasis.interpolate(u).grad
exx = grad[0, 0]
eyy = grad[1, 1]
exy = 0.5 * (grad[0, 1] + grad[1, 0])
syy = lam * (exx + eyy) + 2 * mu * eyy
sxx = lam * (exx + eyy) + 2 * mu * exx
sxy = 2 * mu * exy
pts = mesh.p
p0, p1, p2 = pts[:, mesh.t[0]], pts[:, mesh.t[1]], pts[:, mesh.t[2]]
area = 0.5 * np.abs((p1[0]-p0[0])*(p2[1]-p0[1]) - (p1[1]-p0[1])*(p2[0]-p0[0]))
nv = pts.shape[1]
acc = np.zeros((3, nv)); wacc = np.zeros(nv)
for q in range(3):
    gv = mesh.t[q]
    for k, arr in enumerate((sxx, syy, sxy)):
        np.add.at(acc[k], gv, area * arr[:, q])
    np.add.at(wacc, gv, area)
nodal = acc / wacc[None, :]
sz = -nodal[1]  # compression positive
sx = -nodal[0]

# ---- centreline profile plot ----
mask = np.isclose(pts[0], 0.0, atol=1e-9) & (pts[1] <= 10.0)
z_fem = pts[1, mask]
sz_fem = sz[mask]
order = np.argsort(z_fem)
z_fem, sz_fem = z_fem[order], sz_fem[order]

z_an = np.linspace(0.02, 10.0, 400)
th = np.arctan(a / z_an)
sz_an = p / np.pi * (2 * th + np.sin(2 * th))

fig, ax = plt.subplots(figsize=(6.2, 5.0))
ax.plot(sz_an, z_an, "k-", lw=1.5, label="Boussinesq/Flamant closed form")
sel = (z_fem > 0) & np.isin(np.round(z_fem, 6), np.round([1.0, 2.0, 4.0], 6)) == False
ax.plot(sz_fem[sel], z_fem[sel], "o", ms=3.5, color="tab:red",
        label="FEM (P2, h=0.0625 m)")
for d in (1.0, 2.0, 4.0):
    j = np.argmin(np.abs(z_fem - d))
    ax.plot(sz_fem[j], z_fem[j], "s", ms=7, color="tab:blue", zorder=5)
    ax.annotate(f"z={d:g} m\n{sz_fem[j]:.2f} kPa", (sz_fem[j], z_fem[j]),
                xytext=(8, -4), textcoords="offset points", fontsize=8)
ax.set_ylim(10, 0)
ax.set_xlim(0, 105)
ax.set_xlabel("Vertical stress increase $\\sigma_z$ (kPa, compression positive)")
ax.set_ylabel("Depth z (m)")
ax.grid(alpha=0.3)
ax.legend(loc="lower right", fontsize=8)
fig.tight_layout()
fig.savefig("output/stress_profile.png", dpi=160)
plt.close(fig)

# ---- contour plot near the strip ----
tri = mtri.Triangulation(pts[0], pts[1], mesh.t.T)
fig, ax = plt.subplots(figsize=(7.0, 4.2))
levels = np.linspace(0, 100, 21)
cf = ax.tricontourf(tri, sz, levels=levels, cmap="viridis", extend="max")
fig.colorbar(cf, ax=ax, label="$\\sigma_z$ (kPa, compression positive)")
ax.fill_between([-a, a], -0.15, 0.0, color="tab:red", clip_on=False)
ax.text(0, -0.35, "100 kPa flexible strip load (2 m wide)", ha="center",
        va="bottom", fontsize=8, color="tab:red")
ax.set_xlim(-8, 8)
ax.set_ylim(10, 0)
ax.set_xlabel("x (m)")
ax.set_ylabel("Depth z (m)")
ax.set_title("FEM vertical stress $\\sigma_z$ (P2 mesh, h = 0.0625 m)")
fig.tight_layout()
fig.savefig("output/stress_contour.png", dpi=160)
plt.close(fig)

np.savez("output/centreline_profile.npz", z=z_fem, sigma_z=sz_fem)
print("saved plots and output/centreline_profile.npz")
print("centreline values near targets:",
      {d: float(sz_fem[np.argmin(np.abs(z_fem-d))]) for d in (1.,2.,4.)})
