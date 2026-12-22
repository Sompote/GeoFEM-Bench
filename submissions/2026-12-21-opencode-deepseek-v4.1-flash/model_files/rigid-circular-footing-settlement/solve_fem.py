#!/usr/bin/env python3
"""Axisymmetric Q1 finite-element model of a rigid smooth circular footing
on a homogeneous linear-elastic half-space.

Units: length m, stress kPa (= kN/m^2), force kN, displacement m.
"""
import argparse
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

E_DEFAULT = 20000.0  # kPa
NU_DEFAULT = 0.3
A_FOOT = 1.0        # m
Q_AVG = 100.0       # kPa
P_TARGET = np.pi * A_FOOT**2 * Q_AVG  # kN


def graded_radial(a, n_in, R, n_out, p_in=2.0, growth=1.15):
    """Radial nodes: [0,a] clustered toward r=a, [a,R] geometric growth."""
    # near field: cosine/power clustering toward a (edge singularity)
    s = np.linspace(0.0, 1.0, n_in + 1)
    # r = a*(1 - (1-s)^p): derivative small near s=0? Let's check:
    # r=a*(1-(1-s)^p) -> near s=1, r rises slowly (clustered near a).
    r_in = a * (1.0 - (1.0 - s) ** p_in)
    # far field geometric from a outward
    r_out = [a]
    dr = a / n_in
    while r_out[-1] < R:
        dr *= growth
        r_out.append(min(r_out[-1] + dr, R))
    # drop duplicate a
    return np.concatenate([r_in[:-1], np.array(r_out)])


def graded_depth(a, n_in, H, p_in=2.0, growth=1.15):
    """Depth nodes z from 0 (surface) downward; fine near z=0."""
    s = np.linspace(0.0, 1.0, n_in + 1)
    z_in = a * (s ** p_in)  # clustered near surface z=0
    z_out = [a]
    dz = a / n_in
    while z_out[-1] < H:
        dz *= growth
        z_out.append(min(z_out[-1] + dz, H))
    return np.concatenate([z_in[:-1], np.array(z_out)])


def gauss_1d(n=3):
    if n == 2:
        x = np.array([-1.0, 1.0]) / np.sqrt(3.0)
        w = np.array([1.0, 1.0])
    elif n == 3:
        x = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)])
        w = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
    else:
        raise ValueError
    return x, w


def assemble_solve(r, z, E=E_DEFAULT, nu=NU_DEFAULT, a=A_FOOT, ngp=3):
    nr = len(r)
    nz = len(z)
    nnode = nr * nz
    # Structured quad connectivity
    ii, jj = np.meshgrid(np.arange(nr - 1), np.arange(nz - 1), indexing="xy")
    ii = ii.ravel()
    jj = jj.ravel()
    n1 = jj * nr + ii
    n2 = jj * nr + (ii + 1)
    n3 = (jj + 1) * nr + (ii + 1)
    n4 = (jj + 1) * nr + ii
    elems = np.column_stack([n1, n2, n3, n4])  # (nel,4)
    nel = elems.shape[0]
    node_r = np.tile(r, nz)
    node_z = np.repeat(z, nr)

    rL = node_r[elems[:, 0]]
    rR = node_r[elems[:, 1]]
    zT = node_z[elems[:, 0]]
    zB = node_z[elems[:, 3]]

    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    D = np.array([
        [lam + 2 * mu, lam, lam, 0.0],
        [lam, lam + 2 * mu, lam, 0.0],
        [lam, lam, lam + 2 * mu, 0.0],
        [0.0, 0.0, 0.0, mu],
    ])

    gx, gw = gauss_1d(ngp)
    rows_all = []
    cols_all = []
    vals_all = []
    half_dr = 0.5 * (rR - rL)
    half_dz = 0.5 * (zB - zT)
    J = half_dr * half_dz  # (nel,)

    # element DOF ordering: [ur1,uz1,ur2,uz2,...]
    edof = np.empty((nel, 8), dtype=np.int64)
    edof[:, 0::2] = 2 * elems
    edof[:, 1::2] = 2 * elems + 1

    for xi, wx in zip(gx, gw):
        for eta, wy in zip(gx, gw):
            N = np.array([
                (1 - xi) * (1 - eta) / 4,
                (1 + xi) * (1 - eta) / 4,
                (1 + xi) * (1 + eta) / 4,
                (1 - xi) * (1 + eta) / 4,
            ])
            dNdxi = np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)]) / 4
            dNdeta = np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)]) / 4
            dNdr = dNdxi[None, :] / half_dr[:, None]  # (nel,4)
            dNdz = dNdeta[None, :] / half_dz[:, None]
            r_gp = ((1 - xi) / 2) * rL + ((1 + xi) / 2) * rR
            # B[e, component, local dof]
            B = np.zeros((nel, 4, 8))
            for k in range(4):
                B[:, 0, 2 * k] = dNdr[:, k]
                B[:, 1, 2 * k] = N[k] / r_gp
                B[:, 2, 2 * k + 1] = dNdz[:, k]
                B[:, 3, 2 * k] = dNdz[:, k]
                B[:, 3, 2 * k + 1] = dNdr[:, k]
            weight = 2.0 * np.pi * r_gp * J * wx * wy
            DB = np.einsum("pq,eqi->epi", D, B)
            Ke = np.einsum("epi,epj->eij", B, DB) * weight[:, None, None]
            rows_all.append(np.broadcast_to(edof[:, :, None], (nel, 8, 8)).ravel())
            cols_all.append(np.broadcast_to(edof[:, None, :], (nel, 8, 8)).ravel())
            vals_all.append(Ke.ravel())

    full_ndof = 2 * nnode
    Kfull = sp.coo_matrix(
        (np.concatenate(vals_all),
         (np.concatenate(rows_all), np.concatenate(cols_all))),
        shape=(full_ndof, full_ndof)).tocsr()

    # --- Merge all top-of-footing vertical DOFs into one master delta DOF ---
    top_foot_nodes = np.where((z[0] == 0.0) & (r <= a + 1e-12))[0]  # j=0 row node ids = i
    # node ids along top row are 0..nr-1 (since z[0] first)
    top_foot_nodes = np.where(r <= a + 1e-12)[0]
    foot_uz = 2 * top_foot_nodes + 1
    foot_mask = np.zeros(full_ndof, dtype=bool)
    foot_mask[foot_uz] = True
    mapping = np.full(full_ndof, -1, dtype=np.int64)
    n_not_foot = int(np.sum(~foot_mask))
    mapping[~foot_mask] = np.arange(n_not_foot)
    master = n_not_foot
    mapping[foot_mask] = master
    nred = n_not_foot + 1

    row_red = mapping[np.concatenate(rows_all)]
    col_red = mapping[np.concatenate(cols_all)]
    K = sp.coo_matrix((np.concatenate(vals_all), (row_red, col_red)),
                      shape=(nred, nred)).tocsr()

    # --- Dirichlet constraints ---
    # nodes on axis r=0: ur=0
    axis_nodes = np.arange(0, nnode, nr)  # i=0 for each j
    # bottom row j=nz-1: uz=0
    bottom_nodes = (nz - 1) * nr + np.arange(nr)
    # outer column i=nr-1: ur=0
    outer_nodes = np.arange(nr - 1, nnode, nr)
    constrained_full = np.concatenate([
        2 * axis_nodes,
        2 * bottom_nodes + 1,
        2 * outer_nodes,
    ])
    constrained_red = mapping[constrained_full]
    constrained_red = np.unique(constrained_red[constrained_red != master])
    is_fixed = np.zeros(nred, dtype=bool)
    is_fixed[constrained_red] = True
    is_fixed[master] = True
    free = np.where(~is_fixed)[0]

    Kff = K[free][:, free]
    Kfm = K[free][:, master].toarray().ravel()
    rhs = -Kfm  # delta = 1
    u_free = spla.spsolve(Kff.tocsc(), rhs)
    # reaction conjugate to delta (total vertical load for delta=1)
    Kmf = K[master, free].toarray().ravel()
    R = K[master, master] + Kmf @ u_free
    delta_target = P_TARGET / R
    return dict(R=R, delta_target=delta_target, settlement_mm=delta_target * 1000.0,
                nnode=nnode, nel=nel, nred=nred, nr=nr, nz=nz,
                rmax=r[-1], zmax=z[-1], k=self_report(K, u_free, free, master))


def self_report(K, u_free, free, master):
    return None


def run_case(n_in, p_in, growth, R, H, ngp=3, verbose=True):
    r = graded_radial(A_FOOT, n_in, R, 0, p_in=p_in, growth=growth)
    z = graded_depth(A_FOOT, n_in, H, p_in=p_in, growth=growth)
    t0 = time.time()
    res = assemble_solve(r, z, ngp=ngp)
    dt = time.time() - t0
    if verbose:
        print(f"n_in={n_in} p={p_in} g={growth} R={R:.0e} H={H:.0e} "
              f"nr={res['nr']} nz={res['nz']} nodes={res['nnode']} "
              f"settle={res['settlement_mm']:.6f} mm  Rload={res['R']:.3f} kN  t={dt:.1f}s")
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-in", type=int, default=40)
    ap.add_argument("--p-in", type=float, default=2.0)
    ap.add_argument("--growth", type=float, default=1.2)
    ap.add_argument("--R", type=float, default=1.0e4)
    ap.add_argument("--H", type=float, default=1.0e4)
    ap.add_argument("--ngp", type=int, default=3)
    args = ap.parse_args()
    run_case(args.n_in, args.p_in, args.growth, args.R, args.H, args.ngp)
