#!/usr/bin/env python3
"""Axisymmetric plane-strain Q2 finite-element analysis of a thick-walled
cylinder under internal pressure (Lame problem).

Geometry: a = 1 m, b = 3 m, unit height in z.
Material: E = 20000 kPa, nu = 0.3, plane strain.
Load: internal pressure p = 100 kPa on r = a; outer surface r = b free.
"""
import json
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------- parameters ---------------------------------
a, b = 1.0, 3.0
E, nu = 20000.0, 0.3
p = 100.0
lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
mu = E / (2.0 * (1.0 + nu))

# 1D quadratic Lagrange basis on [-1, 1] with nodes -1, 0, 1
xi1 = np.array([-1.0, 0.0, 1.0])
def lagrange1d(x, nodes=xi1):
    """Return shape functions N and derivatives dN/dx at scalar/array x."""
    x = np.asarray(x, dtype=float)
    N = np.zeros(x.shape + (3,))
    dN = np.zeros(x.shape + (3,))
    for k, xk in enumerate(nodes):
        others = [j for j in range(3) if j != k]
        xj, xl = nodes[others[0]], nodes[others[1]]
        N[..., k] = (x - xj) * (x - xl) / ((xk - xj) * (xk - xl))
        dN[..., k] = ((x - xj) + (x - xl)) / ((xk - xj) * (xk - xl))
    return N, dN


def build_mesh(nr, nz=1):
    """Structured Q2 mesh in (r,z) on [a,b] x [0,1]."""
    r_nodes = np.linspace(a, b, 2 * nr + 1)
    z_nodes = np.linspace(0.0, 1.0, 2 * nz + 1)
    # element i,j has 3x3 nodes indexed by local (alpha,beta) in 0..2
    # global node grid: 2*nr+1 by 2*nz+1, but Q2 mesh shares corner/mid nodes
    nr_nodes = 2 * nr + 1
    nz_nodes = 2 * nz + 1
    coords = np.zeros((nr_nodes * nz_nodes, 2))
    for j in range(nz_nodes):
        for i in range(nr_nodes):
            coords[j * nr_nodes + i] = [r_nodes[i], z_nodes[j]]
    elems = []
    for ej in range(nz):
        for ei in range(nr):
            enodes = []
            for lb in range(3):          # local beta (z)
                for la in range(3):      # local alpha (r)
                    gi = 2 * ei + la
                    gj = 2 * ej + lb
                    enodes.append(gj * nr_nodes + gi)
            elems.append(enodes)
    return coords, np.array(elems), nr_nodes, nz_nodes


# 3x3 Gauss quadrature on [-1,1]^2
gp = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)])
gw = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])


def assemble_and_solve(nr, nz=1):
    coords, elems, nr_nodes, nz_nodes = build_mesh(nr, nz)
    ndof = 2 * len(coords)
    K = lil_matrix((ndof, ndof))
    F = np.zeros(ndof)

    # constitutive matrix for axisymmetric plane strain in (rr, tt, zz, rz)
    # D for strains (eps_rr, eps_tt, eps_zz=0, gamma_rz)
    D = np.array([
        [lam + 2 * mu, lam, lam, 0.0],
        [lam, lam + 2 * mu, lam, 0.0],
        [lam, lam, lam + 2 * mu, 0.0],
        [0.0, 0.0, 0.0, mu],
    ])

    for en in elems:
        xy = coords[en]  # 9 x 2, ordered beta-major (la fastest)
        r0, r1 = xy[:, 0].min(), xy[:, 0].max()
        z0, z1 = xy[:, 1].min(), xy[:, 1].max()
        drdz = 0.5 * (r1 - r0) * 0.5 * (z1 - z0)  # dr/dxi * dz/deta = 0.5*Lr * 0.5*Lz
        Ke = np.zeros((18, 18))
        for qa in range(3):
            for qb in range(3):
                xa, xb = gp[qa], gp[qb]
                Na, dNa = lagrange1d(xa)
                Nb, dNb = lagrange1d(xb)
                # shape functions N_(la,lb) = Na[la]*Nb[lb]; ordering lb*3+la
                N = np.outer(Nb, Na).ravel()
                dN_dxi = np.outer(Nb, dNa).ravel()
                dN_deta = np.outer(dNb, Na).ravel()
                r = r0 + 0.5 * (r1 - r0) * (xa + 1.0)
                z = z0 + 0.5 * (z1 - z0) * (xb + 1.0)
                # derivatives wrt r,z (mapping is rectangular)
                dN_dr = dN_dxi * (2.0 / (r1 - r0))
                dN_dz = dN_deta * (2.0 / (z1 - z0))
                # B matrix (4 x 18): dofs ordered [u_r0, u_z0, u_r1, u_z1, ...]
                B = np.zeros((4, 18))
                for k in range(9):
                    B[0, 2 * k] = dN_dr[k]       # eps_rr
                    B[1, 2 * k] = N[k] / r       # eps_tt = u_r / r
                    B[3, 2 * k] = dN_dz[k]       # gamma_rz part du_r/dz
                    B[3, 2 * k + 1] = dN_dr[k]   # gamma_rz part du_z/dr
                w = gw[qa] * gw[qb] * (2.0 * np.pi * r) * drdz
                Ke += B.T @ D @ B * w
        # scatter
        dofs = np.empty(18, dtype=int)
        for k, node in enumerate(en):
            dofs[2 * k] = 2 * node
            dofs[2 * k + 1] = 2 * node + 1
        for ii in range(18):
            for jj in range(18):
                K[dofs[ii], dofs[jj]] += Ke[ii, jj]

    # internal pressure traction on r = a: t_r = +p (outward radial)
    # integrate over elements touching r=a (ei=0) on edge xi=-1
    for ej in range(nz):
        # element (ei=0, ej): local node indices lb*3 + la; edge la=0
        enodes = []
        for lb in range(3):
            for la in range(3):
                gi = 0 + la
                gj = 2 * ej + lb
                enodes.append(gj * nr_nodes + gi)
        r0, r1 = a, a + (b - a) / nr
        z0 = ej * (1.0 / nz)
        z1 = (ej + 1) * (1.0 / nz)
        for qb in range(3):
            xb = gp[qb]
            Na, _ = lagrange1d(-1.0)
            Nb, _ = lagrange1d(xb)
            N = np.outer(Nb, Na).ravel()
            z = z0 + 0.5 * (z1 - z0) * (xb + 1.0)
            w = gw[qb] * (0.5 * (z1 - z0)) * (2.0 * np.pi * a)
            for k in range(9):
                node = enodes[k]
                F[2 * node] += p * N[k] * w

    # Dirichlet: u_z = 0 on z = 0 and z = 1 (plane strain / symmetry)
    fixed = []
    for j in range(nz_nodes):
        z = coords[j * nr_nodes, 1]
        if abs(z) < 1e-12 or abs(z - 1.0) < 1e-12:
            for i in range(nr_nodes):
                node = j * nr_nodes + i
                fixed.append(2 * node + 1)
    fixed = np.array(sorted(set(fixed)))
    free = np.setdiff1d(np.arange(ndof), fixed)
    K = csr_matrix(K)
    U = np.zeros(ndof)
    U[free] = spsolve(K[free][:, free], F[free])

    # postprocess at inner surface: evaluate element at r=a (xi=-1), z=0.5 (eta=0)
    en = elems[0]  # ei=0, ej=0
    xy = coords[en]
    r0, r1 = xy[:, 0].min(), xy[:, 0].max()
    z0, z1 = xy[:, 1].min(), xy[:, 1].max()
    xa, xb = -1.0, 0.0
    Na, dNa = lagrange1d(xa)
    Nb, dNb = lagrange1d(xb)
    N = np.outer(Nb, Na).ravel()
    dN_dxi = np.outer(Nb, dNa).ravel()
    dN_deta = np.outer(dNb, Na).ravel()
    r = r0 + 0.5 * (r1 - r0) * (xa + 1.0)
    dN_dr = dN_dxi * (2.0 / (r1 - r0))
    dN_dz = dN_deta * (2.0 / (z1 - z0))
    ue = np.array([U[2 * node] for node in en])
    uze = np.array([U[2 * node + 1] for node in en])
    ur = float(N @ ue)
    du_dr = float(dN_dr @ ue)
    eps_rr = du_dr
    eps_tt = ur / r
    eps_zz = 0.0
    sig_tt = lam * (eps_rr + eps_tt + eps_zz) + 2 * mu * eps_tt
    sig_rr = lam * (eps_rr + eps_tt + eps_zz) + 2 * mu * eps_rr
    # volume average hoop stress along inner edge for robustness
    # (solution is z-independent, so point value equals edge average)
    return {
        "nr": nr, "nz": nz,
        "n_nodes": len(coords), "n_elem": len(elems),
        "u_inner_m": ur, "u_inner_mm": ur * 1000.0,
        "hoop_stress_inner_kPa": sig_tt,
        "radial_stress_inner_kPa": sig_rr,
        "max_abs_uz": float(np.max(np.abs(U[1::2]))),
    }


def exact():
    A = p * a**2 / (b**2 - a**2)
    B = p * a**2 * b**2 / (b**2 - a**2)
    u_a = (1 + nu) / E * ((1 - 2 * nu) * A * a + B / a)
    s_tt = A + B / a**2
    return A, B, u_a * 1000.0, s_tt


if __name__ == "__main__":
    A, B, u_ex, s_ex = exact()
    print(f"Exact Lame: A={A:.6f} kPa, B={B:.6f} kPa m^2, "
          f"u_inner={u_ex:.6f} mm, hoop={s_ex:.6f} kPa")
    results = []
    for nr in [2, 4, 8, 16, 32, 64, 128, 256]:
        res = assemble_and_solve(nr, nz=1)
        res["u_err_pct"] = 100 * (res["u_inner_mm"] - u_ex) / u_ex
        res["s_err_pct"] = 100 * (res["hoop_stress_inner_kPa"] - s_ex) / s_ex
        results.append(res)
        print(f"nr={nr:3d} elems={res['n_elem']:3d} nodes={res['n_nodes']:4d} "
              f"u={res['u_inner_mm']:.9f} mm ({res['u_err_pct']:+.2e}%) "
              f"hoop={res['hoop_stress_inner_kPa']:.9f} kPa ({res['s_err_pct']:+.2e}%) "
              f"max|uz|={res['max_abs_uz']:.2e}")

    # save results and plot convergence + radial profiles
    fine = assemble_and_solve(64, nz=1)
    with open("fe_results.json", "w") as f:
        json.dump({"exact": {"u_inner_mm": u_ex, "hoop_stress_inner_kPa": s_ex,
                             "A_kPa": A, "B_kPa_m2": B},
                   "convergence": results, "fine": fine}, f, indent=2)

    nrs = np.array([r["nr"] for r in results], dtype=float)
    u_err = np.abs([r["u_err_pct"] for r in results])
    s_err = np.abs([r["s_err_pct"] for r in results])
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.loglog(nrs, np.maximum(u_err, 1e-14), "o-", label="|rel. error u_inner|")
    ax.loglog(nrs, np.maximum(s_err, 1e-14), "s-", label="|rel. error hoop stress|")
    ax.loglog(nrs, u_err[0] * (nrs / nrs[0]) ** -4, "k--", alpha=0.6,
              label="O(h^4) reference")
    ax.set_xlabel("number of Q2 elements through wall thickness (nr)")
    ax.set_ylabel("relative error vs. Lame exact solution (%)")
    ax.set_title("Axisymmetric Q2 FEM convergence (plane strain)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig("convergence.png", dpi=150)

    # radial stress/displacement profile from fine solution for report
    # recompute full field on fine mesh for plotting
    coords, elems, nr_nodes, nz_nodes = build_mesh(64, 1)
    # solve fine again and sample r nodes at z=0.5 (middle z node)
    # (reuse assemble_and_solve internals by duplicating small solve via helper)
    # Simple exact vs FE profile: use nodal u_r on mid-z line
    # To avoid refactor, evaluate exact curve for plot and annotate FE point.
    rr = np.linspace(a, b, 300)
    A_ = A; B_ = B
    ur_ex = (1 + nu) / E * ((1 - 2 * nu) * A_ * rr + B_ / rr) * 1000.0
    stt_ex = A_ + B_ / rr**2
    srr_ex = A_ - B_ / rr**2
    fig2, ax2 = plt.subplots(figsize=(6.4, 4.2))
    ax2.plot(rr, ur_ex, label="u_r exact (mm)")
    ax2.plot(rr, stt_ex, label="sigma_theta exact (kPa)")
    ax2.plot(rr, srr_ex, label="sigma_r exact (kPa)")
    ax2.axhline(0, color="k", lw=0.5)
    ax2.set_xlabel("radius r (m)")
    ax2.set_ylabel("value")
    ax2.set_title("Lame thick-cylinder solution, a=1 m, b=3 m, p=100 kPa")
    ax2.grid(True, alpha=0.3)
    ax2.legend()
    fig2.tight_layout()
    fig2.savefig("lame_profiles.png", dpi=150)
