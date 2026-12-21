"""
Steady-state axisymmetric finite-element model of a fully penetrating
pumped well in a confined aquifer (Thiem problem).

Geometry: r in [rw, R] = [0.1, 500] m, z in [0, b] = [0, 10] m.
PDE: div(K grad h) = 0  in axisymmetric (r,z) coordinates
Weak form multiplied by 2*pi*r:  int K (grad h . grad v) 2*pi*r dA
Inner boundary r=rw: total pumping Q=0.005 m3/s uniformly over thickness
Outer boundary r=R: constant head h=0 (reference)
Top/bottom z=0,b: no flow (natural)
Drawdown s = -h with respect to the constant head at R.
"""
import json, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import skfem
from skfem import (MeshQuad, ElementQuad1, ElementQuad2, Basis,
                   FacetBasis, BilinearForm, LinearForm, asm,
                   condense, solve)
from skfem.helpers import dot

Q = 0.005       # m3/s
K = 1.0e-4      # m/s
b = 10.0        # m
rw = 0.1        # m
R = 500.0       # m
T = K * b       # m2/s

# ----------------------------------------------------------------------
# Mesh generator: structured graded quad mesh in (r,z)
# ----------------------------------------------------------------------
def make_mesh(nr, nz=4, grading="geometric"):
    if grading == "geometric":
        r = rw * (R / rw) ** (np.arange(nr + 1) / nr)
    else:
        r = np.linspace(rw, R, nr + 1)
    z = np.linspace(0.0, b, nz + 1)
    # ensure r=10 is a node? not required; evaluation by interpolation
    Rg, Zg = np.meshgrid(r, z, indexing="ij")  # shape (nr+1, nz+1)
    pts = np.vstack([Rg.ravel(), Zg.ravel()])
    cells = []
    def nid(i, j):
        return i * (nz + 1) + j
    for i in range(nr):
        for j in range(nz):
            cells.append([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)])
    cells = np.array(cells).T  # (4, ncell)
    return MeshQuad(pts, cells), r, z

def solve_model(nr, nz=4, order=1, grading="geometric"):
    mesh, r, z = make_mesh(nr, nz, grading)
    elem = ElementQuad1() if order == 1 else ElementQuad2()
    basis = Basis(mesh, elem)

    @BilinearForm
    def stiffness(u, v, w):
        return K * dot(u.grad, v.grad) * (2.0 * np.pi * w.x[0])

    A = asm(stiffness, basis)

    # Inner boundary r=rw: total inward pumping Q -> outward Darcy flux
    # q_n = -Q/(2*pi*rw*b), hence integrand on boundary = q_n*2*pi*rw = -Q/b
    inner_facets = mesh.facets_satisfying(lambda x: np.isclose(x[0], rw, rtol=1e-10))
    fbasis = FacetBasis(mesh, elem, facets=inner_facets)

    @LinearForm
    def load(v, w):
        return (-Q / b) * v

    rhs = asm(load, fbasis)

    outer_facets = mesh.facets_satisfying(lambda x: np.isclose(x[0], R, rtol=1e-10))
    D = basis.get_dofs(facets=outer_facets)

    h = solve(*condense(A, rhs, D=D))

    # Extract radial profile at z=0.5*b using unique nodes on a vertical line.
    # Because the exact solution is z-independent and z boundary conditions are
    # natural (no-flow), locate radial nodal values at all z and average over z.
    pts = mesh.p.doflocs if hasattr(mesh.p, 'doflocs') else mesh.p
    # Use Basis dof locations and evaluate nodal values at radial coordinates:
    # for Q1 dofs coincide with mesh vertices.
    if order == 1:
        # nodal values: use basis dofs ordering -> map
        # simpler: use basis.interpolate at quadrature? We instead use
        # mesh vertices and basis.nodal_dofs mapping.
        # In scikit-fem, dof locations for P1 equal mesh vertices ordered as
        # basis.nodal_dofs. Let's reconstruct from basis.doflocs:
        doflocs = basis.doflocs
        rad = doflocs[0]
        zc = doflocs[1]
        # choose nodes closest to z = 0 (all vertical columns identical)
        # group by unique radial coordinate (within tolerance)
        runiq = np.unique(np.round(rad, 12))
        prof = []
        for rv in runiq:
            mask = np.isclose(rad, rv, rtol=1e-10, atol=1e-12)
            prof.append(h[mask].mean())
        prof = np.array(prof)
    else:
        # For Q2, dof locations include midpoints; restrict to vertices at z=0
        # Actually solution is z independent, so any z works. Calculate
        # interpolated values on a fine radial sampling through Basis.
        doflocs = basis.doflocs
        # interpolate along z=b/2 using element containing that line.
        # Easiest: construct 1D sampling using basis.probes? Use linear probe:
        # scikit-fem basis.interpolator... Use basis.interpolate(h) at dense
        # mesh points via Element-wise. Instead sample nodal dofs with rad, z;
        # group by radial coordinate and average over z (valid because z-
        # independent solution, though Q2 has z-mid dofs too).
        rad = doflocs[0]
        runiq = np.unique(np.round(rad, 10))
        prof = np.array([h[np.isclose(rad, rv, rtol=1e-9, atol=1e-11)].mean()
                         for rv in runiq])

    s_w = -prof[np.argmin(np.abs(runiq - rw))]
    # evaluate at r=10 by linear interpolation of the FE nodal profile
    s_10 = -np.interp(10.0, runiq, prof)
    # also interpolate at r=100 for profile comparison
    return {"nr": nr, "nz": nz, "order": order,
            "ndofs": int(basis.N), "nelems": int(mesh.t.shape[1]),
            "s_w": float(s_w), "s_10": float(s_10),
            "r": runiq, "s": -prof}

if __name__ == "__main__":
    import sys
    exact_w = Q / (2 * np.pi * T) * np.log(R / rw)
    exact_10 = Q / (2 * np.pi * T) * np.log(R / 10.0)
    print("Exact Thiem: s(rw)=%.8f m, s(10)=%.8f m" % (exact_w, exact_10))
    results = []
    for order in [1, 2]:
        for nr in [25, 50, 100, 200, 400]:
            t0 = time.time()
            res = solve_model(nr, nz=4, order=order)
            dt = time.time() - t0
            ew = abs(res["s_w"] - exact_w) / exact_w * 100
            e10 = abs(res["s_10"] - exact_10) / exact_10 * 100
            print("P%d nr=%4d ndofs=%7d s_w=%.6f (err %.4f%%) s_10=%.6f (err %.4f%%) %.2fs"
                  % (order, nr, res["ndofs"], res["s_w"], ew, res["s_10"], e10, dt))
            results.append(res)
    # Save results table and profile plot for finest P2
    out = {"exact_w": exact_w, "exact_10": exact_10,
           "results": [{k: v for k, v in r.items() if k not in ("r", "s")}
                       for r in results]}
    with open("output/fem_convergence.json", "w") as f:
        json.dump(out, f, indent=2)
    finest = results[-1]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    rline = np.logspace(np.log10(rw), np.log10(R), 500)
    ax.semilogx(rline, Q/(2*np.pi*T)*np.log(R/rline), "k-", lw=2, label="Thiem exact")
    # plot finest mesh profile (coarse subsample)
    rr = finest["r"]; ss = finest["s"]
    mask = (rr >= rw*0.999) & (rr <= R)
    ax.semilogx(rr[mask], ss[mask], "o", ms=3, mfc="none", label="FEM P2 (nr=400)")
    ax.set_xlabel("r (m)"); ax.set_ylabel("Drawdown s (m)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    ax.set_title("Steady drawdown around pumped well (confined aquifer)")
    fig.tight_layout()
    fig.savefig("output/drawdown_profile.png", dpi=150)
    print("saved output/fem_convergence.json, output/drawdown_profile.png")
