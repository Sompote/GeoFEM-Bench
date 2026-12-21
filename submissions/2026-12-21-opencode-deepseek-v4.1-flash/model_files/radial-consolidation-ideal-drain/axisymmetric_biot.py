#!/usr/bin/env python3
"""Axisymmetric coupled Biot consolidation FE for a vertical-drain unit cell.

Tier A benchmark: ideal drain, equal vertical strain (rigid plate), Barron (1948).

Unknowns: displacement (u_r,u_z) in vector P2, excess pore pressure p in P1.
Weak form (tension positive):
    int_Omega sigma':eps(v) dV - int_Omega p div(v) dV = int_Gamma t.v dA
    int_Omega q div(du/dt) dV + int_Omega (k/gamma_w) grad p . grad q dV = 0
Axisymmetric volume element dV = 2*pi*r dr dz.
"""
import argparse
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from skfem import (
    MeshTri, Basis, ElementTriP2, ElementTriP1, ElementVector,
    BilinearForm, LinearForm, FacetBasis, asm,
)

# Problem parameters (SI-ish consistent units: m, s, kPa, kN/m3)
rw = 0.025
re = 0.75
H = 10.0
E = 2000.0          # constrained modulus M = E(1-nu)/((1+nu)(1-2nu)) = E for nu=0 [kPa]
nu = 0.0
G = E / (2.0 * (1.0 + nu))
k = 1.0e-9          # horizontal permeability [m/s]
gamma_w = 9.81      # [kN/m3]
q_load = 50.0       # applied pressure [kPa]
ch = k * E / gamma_w  # [m2/s]


def make_mesh(nr, nz, grade=1.08, z_grade=1.0):
    # Radial coordinate graded toward the drain (fine at r=rw)
    # geometric spacing: dr_i = dr0 * grade**i
    if abs(grade - 1.0) < 1e-12:
        r = np.linspace(rw, re, nr + 1)
    else:
        n = nr
        # solve for dr0 such that sum dr0*grade**i = re-rw
        ratios = grade ** np.arange(n)
        dr0 = (re - rw) / ratios.sum()
        dr = dr0 * ratios
        r = np.concatenate([[rw], rw + np.cumsum(dr)])
        r[-1] = re
    if abs(z_grade - 1.0) < 1e-12:
        z = np.linspace(0.0, H, nz + 1)
    else:
        # symmetric grading toward top and bottom? simple: cluster ends
        xi = np.linspace(0.0, 1.0, nz + 1)
        # blend linear with cosine clustering
        z = H * (0.5 - 0.5 * np.cos(np.pi * xi)) if z_grade < 0 else H * xi
    # ensure exact coordinates monotone
    mesh = MeshTri.init_tensor(r, z)
    return mesh


def build_system(mesh, inner_bc="free", rough_top=False, verbose=False):
    bu = Basis(mesh, ElementVector(ElementTriP2()), intorder=3)
    bp = Basis(mesh, ElementTriP1(), intorder=3)
    nu_dof = bu.N
    np_dof = bp.N

    @BilinearForm
    def elasticity(u, v, w):
        r = w.x[0]
        # strain components
        err_u = u.grad[0][0]
        ett_u = u.value[0] / r
        ezz_u = u.grad[1][1]
        grz_u = u.grad[1][0] + u.grad[0][1]
        err_v = v.grad[0][0]
        ett_v = v.value[0] / r
        ezz_v = v.grad[1][1]
        grz_v = v.grad[1][0] + v.grad[0][1]
        return (E * (err_u * err_v + ett_u * ett_v + ezz_u * ezz_v)
                + G * grz_u * grz_v) * (2.0 * np.pi * r)

    @BilinearForm
    def coupling(p, v, w):
        # p = trial scalar pressure, v = test vector displacement
        r = w.x[0]
        div_v = v.grad[0][0] + v.value[0] / r + v.grad[1][1]
        return p.value * div_v * (2.0 * np.pi * r)

    @BilinearForm
    def permeability(p, q, w):
        r = w.x[0]
        return (k / gamma_w) * (p.grad[0] * q.grad[0]
                                + p.grad[1] * q.grad[1]) * (2.0 * np.pi * r)

    @LinearForm
    def top_load(v, w):
        r = w.x[0]
        return (-q_load) * v.value[1] * (2.0 * np.pi * r)

    K = asm(elasticity, bu)
    B = asm(coupling, bp, bu)     # (nu_dof, np_dof): rows displacement, cols pressure
    Hmat = asm(permeability, bp)

    # Top boundary linear form
    top_facets = mesh.facets_satisfying(lambda x: np.isclose(x[1], H))
    fb_top = FacetBasis(mesh, ElementVector(ElementTriP2()), facets=top_facets, intorder=3)
    f = asm(top_load, fb_top)

    # DOF classification using doflocs
    doflocs = bu.doflocs  # shape (2, nu_dof)
    si = bu.split_indices()
    comp_r, comp_z = si[0], si[1]

    tol = 1e-8
    outer_ur = comp_r[np.isclose(doflocs[0, comp_r], re, atol=tol)]
    bottom_uz = comp_z[np.isclose(doflocs[1, comp_z], 0.0, atol=tol)]
    top_uz = comp_z[np.isclose(doflocs[1, comp_z], H, atol=tol)]
    inner_ur = comp_r[np.isclose(doflocs[0, comp_r], rw, atol=tol)]

    # Build reduced displacement map
    map_idx = -np.ones(nu_dof, dtype=int)
    dirichlet = set(outer_ur.tolist()) | set(bottom_uz.tolist())
    if inner_bc == "fixed":
        dirichlet |= set(inner_ur.tolist())
    if inner_bc == "zero_ur_all":
        dirichlet |= set(comp_r.tolist())
    tied = set(top_uz.tolist())
    if rough_top:
        top_ur = comp_r[np.isclose(doflocs[1, comp_r], H, atol=tol)]
        dirichlet |= set(top_ur.tolist())

    free_list = [i for i in range(nu_dof) if i not in dirichlet and i not in tied]
    nfree = len(free_list)
    master = nfree
    nured = nfree + 1
    for idx, i in enumerate(free_list):
        map_idx[i] = idx
    for i in tied:
        map_idx[i] = master

    rows, cols = [], []
    for i in range(nu_dof):
        if map_idx[i] >= 0:
            rows.append(i)
            cols.append(map_idx[i])
    T = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(nu_dof, nured))

    K_red = (T.T @ K @ T).tocsc()
    B_red = (T.T @ B).tocsr()
    f_red = np.asarray(T.T @ f).ravel()

    # pressure Dirichlet at drain r=rw
    p_r = bp.doflocs[0]
    p_dir = np.isclose(p_r, rw, atol=tol)
    p_free = np.where(~p_dir)[0]
    B_f = B_red[:, p_free].tocsc()
    H_f = Hmat[p_free][:, p_free].tocsc()

    if verbose:
        print(f"  mesh elems={mesh.nelements}, disp full={nu_dof}, disp red={nured}, "
              f"p full={np_dof}, p free={len(p_free)}")
    return dict(K=K_red, Bf=B_f, Hf=H_f, f=f_red, nured=nured, master=master,
                T=T, bu=bu, bp=bp, p_free=p_free)


def solve_transient(sys, dt_schedule, times_out_days, verbose=True):
    """dt_schedule: list of (t_end_seconds, dt_seconds) segments."""
    K, Bf, Hf, f = sys["K"], sys["Bf"], sys["Hf"], sys["f"]
    nured = sys["nured"]
    npf = Bf.shape[1]
    U_red = np.zeros(nured)
    P_free = np.zeros(npf)  # not needed for BE but stored for diagnostics
    t = 0.0
    outputs = {}
    out_times = sorted([(td * 86400.0, td) for td in times_out_days])

    for seg_idx, (t_end, dt) in enumerate(dt_schedule):
        # number of steps in segment
        nsteps = max(1, int(round((t_end - t) / dt)))
        dt_eff = (t_end - t) / nsteps
        # build and factor system for this dt
        A = sp.bmat([[K, -Bf],
                     [(1.0 / dt_eff) * Bf.T, Hf]], format="csc")
        lu = spla.splu(A)
        rhs = np.zeros(nured + npf)
        rhs[:nured] = f
        for step in range(nsteps):
            rhs[nured:] = (1.0 / dt_eff) * (Bf.T @ U_red)
            sol = lu.solve(rhs)
            U_red = sol[:nured]
            P_free = sol[nured:]
            t = t + dt_eff
            for (t_target, td) in out_times:
                if td not in outputs and t >= t_target - 1e-6:
                    outputs[td] = (t, -U_red[sys["master"]], U_red)
        if verbose:
            s = -U_red[sys["master"]]
            print(f"  seg {seg_idx}: t={t/86400:.4f} d, settlement={s:.6f} m, "
                  f"pavg? p[min,max]=({P_free.min():.3f},{P_free.max():.3f})")
    return outputs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nr", type=int, default=40)
    ap.add_argument("--nz", type=int, default=2)
    ap.add_argument("--grade", type=float, default=1.08)
    ap.add_argument("--inner-bc", choices=["free", "fixed", "zero_ur_all"], default="free")
    ap.add_argument("--rough-top", action="store_true")
    ap.add_argument("--dt", type=float, default=0.25, help="base dt in days after 1 day")
    ap.add_argument("--out", type=str, default="")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    mesh = make_mesh(args.nr, args.nz, grade=args.grade)
    sys = build_system(mesh, inner_bc=args.inner_bc, rough_top=args.rough_top,
                       verbose=True)
    if args.verbose:
        print("assembly time", time.time() - t0)

    # Start with small steps for the loading jump, then ramp to base dt
    day = 86400.0
    dt_base = args.dt * day
    schedule = [
        (0.01 * day, 0.002 * day),
        (0.05 * day, 0.01 * day),
        (0.2 * day, 0.05 * day),
        (1.0 * day, 0.1 * day),
        (40.0 * day, dt_base),
    ]
    # schedule expects absolute t_end; above entries are absolute times
    outputs = solve_transient(sys, schedule, [10.0, 40.0], verbose=args.verbose)
    print(f"parameters: nr={args.nr} nz={args.nz} grade={args.grade} "
          f"inner_bc={args.inner_bc} rough_top={args.rough_top} dt={args.dt} d")
    for td in [10.0, 40.0]:
        if td in outputs:
            tsec, s, _ = outputs[td]
            print(f"t={td} d (t={tsec/86400:.3f} d): settlement = {s:.6f} m "
                  f"(U={s/0.25:.5f})")
    print("total wall time", time.time() - t0)


if __name__ == "__main__":
    main()
