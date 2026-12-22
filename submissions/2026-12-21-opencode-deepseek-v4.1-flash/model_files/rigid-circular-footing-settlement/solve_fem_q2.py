#!/usr/bin/env python3
"""Axisymmetric Q2 (biquadratic) finite-element model of a rigid smooth
circular footing on a homogeneous linear-elastic half-space.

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


def graded_radial(a, n_in, R, p_in=2.0, growth=1.1):
    s = np.linspace(0.0, 1.0, n_in + 1)
    r_in = a * (1.0 - (1.0 - s) ** p_in)
    r_out = [a]
    dr = a / n_in
    while r_out[-1] < R:
        dr *= growth
        r_out.append(min(r_out[-1] + dr, R))
    return np.concatenate([r_in[:-1], np.array(r_out)])


def graded_depth(a, n_in, H, p_in=2.0, growth=1.1):
    s = np.linspace(0.0, 1.0, n_in + 1)
    z_in = a * (s ** p_in)
    z_out = [a]
    dz = a / n_in
    while z_out[-1] < H:
        dz *= growth
        z_out.append(min(z_out[-1] + dz, H))
    return np.concatenate([z_in[:-1], np.array(z_out)])


def refine_nodes(x):
    """Insert midpoint between consecutive nodes -> Q2 node locations."""
    out = np.empty(2 * len(x) - 1)
    out[0::2] = x
    out[1::2] = 0.5 * (x[:-1] + x[1:])
    return out


def gauss_1d(n=4):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def assemble_solve(r_lin, z_lin, E=E_DEFAULT, nu=NU_DEFAULT, a=A_FOOT, ngp=4):
    """r_lin, z_lin are the element-corner (coarse) node coordinates."""
    nr_e = len(r_lin) - 1
    nz_e = len(z_lin) - 1
    r = refine_nodes(r_lin)
    z = refine_nodes(z_lin)
    nr = len(r)
    nz = len(z)
    nnode = nr * nz

    # Element connectivity: 9-node tensor ordering (b=0..2 outer, a=0..2 inner)
    # local sequence: corners and mids and center via (a,b) grid
    ie, je = np.meshgrid(np.arange(nr_e), np.arange(nz_e), indexing="xy")
    ie = ie.ravel()
    je = je.ravel()
    nel = ie.size
    elems = np.empty((nel, 9), dtype=np.int64)
    a_list = []
    b_list = []
    for b in range(3):
        for a_i in range(3):
            li = b * 3 + a_i
            ni = 2 * ie + a_i
            nj = 2 * je + b
            elems[:, li] = nj * nr + ni
            a_list.append(a_i)
            b_list.append(b)
    a_idx = np.array(a_list)
    b_idx = np.array(b_list)
    xi_nodes = np.array([-1.0, 0.0, 1.0])
    L = {
        -1: lambda t: 0.5 * t * (t - 1.0),
        0: lambda t: 1.0 - t * t,
        1: lambda t: 0.5 * t * (t + 1.0),
    }
    dL = {
        -1: lambda t: t - 0.5,
        0: lambda t: -2.0 * t,
        1: lambda t: t + 0.5,
    }

    node_r = np.tile(r, nz)
    node_z = np.repeat(z, nr)
    zT = z_lin[:-1]
    rL = r_lin[:-1]
    half_dr = 0.5 * (r_lin[1:] - r_lin[:-1])
    half_dz = 0.5 * (z_lin[1:] - z_lin[:-1])
    # index per element arrays
    hr_e = half_dr[ie]
    hz_e = half_dz[je]
    rc_e = 0.5 * (r_lin[:-1] + r_lin[1:])[ie]
    zc_e = 0.5 * (z_lin[:-1] + z_lin[1:])[je]
    J = hr_e * hz_e

    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    D = np.array([
        [lam + 2 * mu, lam, lam, 0.0],
        [lam, lam + 2 * mu, lam, 0.0],
        [lam, lam, lam + 2 * mu, 0.0],
        [0.0, 0.0, 0.0, mu],
    ])

    edof = np.empty((nel, 18), dtype=np.int64)
    edof[:, 0::2] = 2 * elems
    edof[:, 1::2] = 2 * elems + 1

    gx, gw = gauss_1d(ngp)
    Ke_acc = np.zeros((nel, 18, 18))
    for xi, wx in zip(gx, gw):
        for eta, wy in zip(gx, gw):
            N = np.empty(9)
            dNdxi = np.empty(9)
            dNdeta = np.empty(9)
            for l in range(9):
                ai = xi_nodes[a_idx[l]]
                bi = xi_nodes[b_idx[l]]
                N[l] = L[ai](xi) * L[bi](eta)
                dNdxi[l] = dL[ai](xi) * L[bi](eta)
                dNdeta[l] = L[ai](xi) * dL[bi](eta)
            dNdr = dNdxi[None, :] / hr_e[:, None]
            dNdz = dNdeta[None, :] / hz_e[:, None]
            r_gp = rc_e + hr_e * xi
            B = np.zeros((nel, 4, 18))
            for k in range(9):
                B[:, 0, 2 * k] = dNdr[:, k]
                B[:, 1, 2 * k] = N[k] / r_gp
                B[:, 2, 2 * k + 1] = dNdz[:, k]
                B[:, 3, 2 * k] = dNdz[:, k]
                B[:, 3, 2 * k + 1] = dNdr[:, k]
            weight = 2.0 * np.pi * r_gp * J * wx * wy
            DB = np.einsum("pq,eqi->epi", D, B)
            Ke_acc += np.einsum("epi,epj->eij", B, DB) * weight[:, None, None]

    rows = np.broadcast_to(edof[:, :, None], (nel, 18, 18)).ravel()
    cols = np.broadcast_to(edof[:, None, :], (nel, 18, 18)).ravel()
    full_ndof = 2 * nnode
    Kfull = sp.coo_matrix((Ke_acc.ravel(), (rows, cols)),
                          shape=(full_ndof, full_ndof)).tocsr()

    # Merge top-of-footing vertical DOFs (z=0 row j=0, r<=a) into master delta
    top_foot_nodes = np.where(r <= a + 1e-12)[0]  # j=0 -> node ids 0..nr-1
    foot_uz = 2 * top_foot_nodes + 1
    foot_mask = np.zeros(full_ndof, dtype=bool)
    foot_mask[foot_uz] = True
    mapping = np.full(full_ndof, -1, dtype=np.int64)
    n_not_foot = int(np.sum(~foot_mask))
    mapping[~foot_mask] = np.arange(n_not_foot)
    master = n_not_foot
    mapping[foot_mask] = master
    nred = n_not_foot + 1
    Kfull_coo = Kfull.tocoo()
    K = sp.coo_matrix((Kfull_coo.data,
                       (mapping[Kfull_coo.row], mapping[Kfull_coo.col])),
                      shape=(nred, nred)).tocsr()

    # Dirichlet: axis ur=0; bottom uz=0; outer ur=0
    axis_nodes = np.arange(0, nnode, nr)
    bottom_nodes = (nz - 1) * nr + np.arange(nr)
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
    u_free = spla.spsolve(Kff.tocsc(), -Kfm)
    Kmf = K[master, free].toarray().ravel()
    R = K[master, master] + Kmf @ u_free
    delta_target = P_TARGET / R
    return dict(R=R, delta_target=delta_target,
                settlement_mm=delta_target * 1000.0,
                nnode=nnode, nel=nel, nred=nred, nr=nr, nz=nz,
                rmax=r[-1], zmax=z[-1])


def run_case(n_in, p_in, growth, R, H, ngp=4, verbose=True):
    r_lin = graded_radial(A_FOOT, n_in, R, p_in=p_in, growth=growth)
    z_lin = graded_depth(A_FOOT, n_in, H, p_in=p_in, growth=growth)
    t0 = time.time()
    res = assemble_solve(r_lin, z_lin, ngp=ngp)
    dt = time.time() - t0
    if verbose:
        print(f"Q2 n_in={n_in} p={p_in} g={growth} R={R:.0e} H={H:.0e} "
              f"nr={res['nr']} nz={res['nz']} nodes={res['nnode']} "
              f"settle={res['settlement_mm']:.6f} mm  Rload={res['R']:.3f} kN  t={dt:.1f}s")
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-in", type=int, default=40)
    ap.add_argument("--p-in", type=float, default=2.0)
    ap.add_argument("--growth", type=float, default=1.1)
    ap.add_argument("--R", type=float, default=1.0e4)
    ap.add_argument("--H", type=float, default=1.0e4)
    ap.add_argument("--ngp", type=int, default=4)
    args = ap.parse_args()
    run_case(args.n_in, args.p_in, args.growth, args.R, args.H, args.ngp)
