#!/usr/bin/env python3
"""Axisymmetric finite-element model of a pressurised spherical cavity.

Coordinates in the meridional mesh are (x, y) = (cylindrical radius r, axial z).
The quarter-annulus 1 <= sqrt(x^2+y^2) <= b, x >= 0, y >= 0 represents one
quarter of the full meridional cross-section, with symmetry on y = 0 and the
regularity condition u_r = 0 on the axis x = 0.

Units: lengths in m, stresses/moduli in kPa, displacements computed in m.
"""

import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import spsolve

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from skfem import (
    MeshTri, Basis, FacetBasis, ElementVector, ElementTriP2,
    BilinearForm, LinearForm, asm, condense,
)
from skfem.helpers import grad

# ---------------------------------------------------------------------------
# Problem parameters
# ---------------------------------------------------------------------------
A_CAVITY = 1.0       # cavity radius [m]
P_PRESSURE = 100.0   # internal pressure increment [kPa]
E_MOD = 20000.0      # Young's modulus [kPa]
NU = 0.3             # Poisson's ratio
B_OUTER = 100.0      # truncated outer radius [m]

LAM = E_MOD * NU / ((1.0 + NU) * (1.0 - 2.0 * NU))
MU = E_MOD / (2.0 * (1.0 + NU))
# Analytical infinite-medium reference (used only for verification, never tuning)
C_EXACT = P_PRESSURE * A_CAVITY**3 / (4.0 * MU)
U_WALL_EXACT_M = C_EXACT / A_CAVITY**2


def build_mesh(nr: int, nt: int, b: float = B_OUTER) -> MeshTri:
    """Structured triangular mesh of a quarter annulus with log-radial spacing.

    nr radial layers and nt angular sectors in 0 <= theta <= pi/2.
    The logarithmic radial distribution clusters points near the cavity wall
    while still resolving the decaying far field over two decades in radius.
    """
    s = np.linspace(0.0, 1.0, nr + 1)
    radii = A_CAVITY * (b / A_CAVITY) ** s
    theta = np.linspace(0.0, 0.5 * np.pi, nt + 1)

    points = np.empty((2, (nr + 1) * (nt + 1)), dtype=float)
    for i, r in enumerate(radii):
        for j, th in enumerate(theta):
            x = r * np.cos(th)
            y = r * np.sin(th)
            if j == 0:
                y = 0.0
            if j == nt:
                x = 0.0
            points[0, i * (nt + 1) + j] = x
            points[1, i * (nt + 1) + j] = y

    tris = []
    for i in range(nr):
        for j in range(nt):
            n00 = i * (nt + 1) + j
            n10 = (i + 1) * (nt + 1) + j
            n11 = (i + 1) * (nt + 1) + j + 1
            n01 = i * (nt + 1) + j + 1
            tris.append((n00, n10, n11))
            tris.append((n00, n11, n01))
    t = np.asarray(tris, dtype=int).T
    return MeshTri(points, t)


@BilinearForm
def axisymmetric_elasticity(u, v, w):
    """Axisymmetric linear elasticity weak form (factor 2*pi*r omitted)."""
    r = w.x[0]
    gu = grad(u)
    gv = grad(v)

    # grad(u)[component, coordinate]
    err_u = gu[0, 0]
    ezz_u = gu[1, 1]
    gam_u = gu[0, 1] + gu[1, 0]      # engineering shear strain gamma_rz
    eth_u = u[0] / r

    err_v = gv[0, 0]
    ezz_v = gv[1, 1]
    gam_v = gv[0, 1] + gv[1, 0]
    eth_v = v[0] / r

    tr_u = err_u + ezz_u + eth_u
    tr_v = err_v + ezz_v + eth_v

    stress_work = (
        LAM * tr_u * tr_v
        + 2.0 * MU * (err_u * err_v + ezz_u * ezz_v + eth_u * eth_v)
        + MU * gam_u * gam_v
    )
    return r * stress_work


@LinearForm
def cavity_pressure(v, w):
    """Consistent nodal load for internal pressure p on the cavity wall.

    w.n is the outward normal of the solid mesh, which points into the cavity.
    The pressure traction on the solid is t = -p * n.  The axisymmetric
    volume factor contributes r = w.x[0].
    """
    r = w.x[0]
    t_x = -P_PRESSURE * w.n[0]
    t_y = -P_PRESSURE * w.n[1]
    return r * (t_x * v[0] + t_y * v[1])


def dofs_for_component_on_facets(basis, facets, component_key):
    """Return all DOFs of one displacement component on a facet set."""
    view = basis.get_dofs(facets=facets)
    parts = []
    for attr in ("nodal", "edge", "facet", "interior"):
        mapping = getattr(view, attr, None)
        if mapping and component_key in mapping:
            parts.append(np.asarray(mapping[component_key], dtype=int))
    if not parts:
        return np.zeros(0, dtype=int)
    return np.unique(np.concatenate(parts))


def solve_level(nr: int, nt: int, b: float = B_OUTER, verbose: bool = True):
    t0 = time.time()
    mesh = build_mesh(nr, nt, b)
    elem = ElementVector(ElementTriP2())
    basis = Basis(mesh, elem, intorder=4)

    # Geometry-based boundary facet selection on the faceted mesh.
    bf = mesh.boundary_facets()
    p = mesh.p
    node_r = np.hypot(p[0], p[1])
    facet_node_r = node_r[mesh.facets[:, bf]]       # (2, n_boundary_facets)
    # Curved boundaries: both facet endpoints lie on the corresponding sphere.
    inner_facets = bf[np.all(np.isclose(facet_node_r, A_CAVITY, atol=1e-12), axis=0)]
    outer_facets = bf[np.all(np.isclose(facet_node_r, b, atol=1e-10), axis=0)]
    facet_node_xy = p[:, mesh.facets[:, bf]]
    sym_facets = bf[np.all(np.isclose(facet_node_xy[1], 0.0, atol=1e-12), axis=0)]
    axis_facets = bf[np.all(np.isclose(facet_node_xy[0], 0.0, atol=1e-12), axis=0)]
    mid = p[:, mesh.facets[:, bf]].mean(axis=1)

    if verbose:
        print(f"mesh nr={nr} nt={nt}: {mesh.p.shape[1]} nodes, {mesh.nelements} triangles; "
              f"inner={len(inner_facets)} outer={len(outer_facets)} "
              f"sym={len(sym_facets)} axis={len(axis_facets)} facets")

    K = asm(axisymmetric_elasticity, basis)

    facet_basis = FacetBasis(mesh, elem, facets=inner_facets, dofs=basis.dofs, intorder=4)
    f = asm(cavity_pressure, facet_basis)

    # Boundary conditions: fixed outer boundary; symmetry u_z=0 on y=0;
    # regularity u_r=0 on the axis x=0.
    outer_dofs = basis.get_dofs(facets=outer_facets).all()
    sym_dofs = dofs_for_component_on_facets(basis, sym_facets, "u^2")
    axis_dofs = dofs_for_component_on_facets(basis, axis_facets, "u^1")
    D = np.unique(np.concatenate([outer_dofs, sym_dofs, axis_dofs]))

    x = np.zeros(basis.N)
    Kc, fc, xbc, I = condense(K, f, x=x, D=D)
    uc = spsolve(Kc.tocsc(), fc)
    u = xbc.copy()
    u[I] = uc

    # Radial displacement at cavity-wall vertices (all lie exactly on r=a).
    p = mesh.p
    r_nodes = np.hypot(p[0], p[1])
    wall_nodes = np.where(np.isclose(r_nodes, A_CAVITY, atol=1e-12))[0]
    dof_x = basis.dofs.nodal_dofs[0, wall_nodes]
    dof_y = basis.dofs.nodal_dofs[1, wall_nodes]
    ux = u[dof_x]
    uy = u[dof_y]
    ur = (ux * p[0, wall_nodes] + uy * p[1, wall_nodes]) / A_CAVITY
    u_wall_mean = float(np.mean(ur))
    u_wall_min = float(np.min(ur))
    u_wall_max = float(np.max(ur))
    u_wall_std = float(np.std(ur))

    # Equatorial radial profile (y=0) for plotting/verification.
    eq_nodes = np.where(np.isclose(p[1], 0.0, atol=1e-12))[0]
    order = np.argsort(p[0, eq_nodes])
    eq_nodes = eq_nodes[order]
    eq_r = p[0, eq_nodes]
    eq_ur = u[basis.dofs.nodal_dofs[0, eq_nodes]]
    exact_profile = C_EXACT / eq_r**2

    # Strain energy check (optional)
    energy = 0.5 * float(u @ (K @ u))
    elapsed = time.time() - t0
    if verbose:
        print(f"  DOFs={basis.N}, u_wall={u_wall_mean*1000:.6f} mm "
              f"(spread {u_wall_std*1e3:.2e} mm), exact={U_WALL_EXACT_M*1000:.6f} mm, "
              f"rel.err={(u_wall_mean-U_WALL_EXACT_M)/U_WALL_EXACT_M:.3e}, "
              f"time={elapsed:.2f}s")

    return {
        "nr": nr,
        "nt": nt,
        "nodes": int(mesh.p.shape[1]),
        "triangles": int(mesh.nelements),
        "dofs": int(basis.N),
        "u_wall_m": u_wall_mean,
        "u_wall_mm": u_wall_mean * 1000.0,
        "u_wall_min_mm": u_wall_min * 1000.0,
        "u_wall_max_mm": u_wall_max * 1000.0,
        "u_wall_std_mm": u_wall_std * 1000.0,
        "rel_error_vs_exact": (u_wall_mean - U_WALL_EXACT_M) / U_WALL_EXACT_M,
        "energy": energy,
        "time_s": elapsed,
        "eq_r": eq_r,
        "eq_ur_mm": eq_ur * 1000.0,
        "exact_profile_mm": exact_profile * 1000.0,
        "mesh": mesh,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="run a single coarse mesh")
    args = parser.parse_args()

    outdir = Path(__file__).resolve().parent
    if args.quick:
        res = solve_level(24, 16)
        print(json.dumps({k: v for k, v in res.items() if np.isscalar(v)}, indent=2))
        return

    # Three successively refined P2 meshes for a convergence check.
    levels = [(24, 16), (40, 28), (64, 44), (96, 64), (144, 96)]
    results = []
    for nr, nt in levels:
        results.append(solve_level(nr, nt))

    # Save convergence table.
    csv_path = outdir / "convergence_axisym.csv"
    fields = [
        "nr", "nt", "nodes", "triangles", "dofs",
        "u_wall_mm", "u_wall_min_mm", "u_wall_max_mm", "u_wall_std_mm",
        "rel_error_vs_exact", "time_s",
    ]
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in results:
            w.writerow({k: r[k] for k in fields})

    # Plot convergence and radial profile.
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))

    ax = axes[0]
    dofs = [r["dofs"] for r in results]
    uvals = [r["u_wall_mm"] for r in results]
    ax.plot(dofs, uvals, "o-", label="Axi-symmetric P2 FEM")
    ax.axhline(U_WALL_EXACT_M * 1000.0, color="k", ls="--", lw=1.0,
               label=f"Analytical: {U_WALL_EXACT_M*1000:.4f} mm")
    ax.set_xscale("log")
    ax.set_xlabel("Number of displacement DOFs")
    ax.set_ylabel("Radial wall displacement $u_r(a)$ (mm)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    last = results[-1]
    ax.plot(last["eq_r"], last["exact_profile_mm"], "k-", lw=1.5,
            label="Analytical $C/r^2$")
    ax.plot(last["eq_r"], last["eq_ur_mm"], "o", ms=3.5,
            label="FEM (finest mesh, equator)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Radius $r$ (m)")
    ax.set_ylabel("Radial displacement (mm)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig_path = outdir / "convergence_axisym.png"
    fig.savefig(fig_path, dpi=180)

    # Save full numerical summary.
    summary = {
        "software": {
            "solver": "scikit-fem 12.0.2",
            "python": "3.11.15",
            "numpy": np.__version__,
            "scipy": __import__("scipy").__version__,
            "matplotlib": matplotlib.__version__,
        },
        "parameters": {
            "E_kPa": E_MOD,
            "nu": NU,
            "p_kPa": P_PRESSURE,
            "a_m": A_CAVITY,
            "b_m": B_OUTER,
            "lambda_kPa": LAM,
            "mu_kPa": MU,
        },
        "u_wall_exact_mm": U_WALL_EXACT_M * 1000.0,
        "levels": [
            {k: v for k, v in r.items()
             if k not in ("eq_r", "eq_ur_mm", "exact_profile_mm", "mesh")}
            for r in results
        ],
    }
    with open(outdir / "fe_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print(f"Convergence table written to {csv_path}")
    print(f"Summary written to {outdir / 'fe_summary.json'}")
    print(f"Plot written to {fig_path}")


if __name__ == "__main__":
    main()
