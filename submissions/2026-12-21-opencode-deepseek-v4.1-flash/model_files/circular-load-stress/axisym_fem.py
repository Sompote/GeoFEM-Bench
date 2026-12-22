#!/usr/bin/env python3
"""Axisymmetric Q4 FEM for a uniformly loaded circular area on an elastic half-space.

Units: kPa, m, kN.  Sign convention in the solver: z is upward, tension positive.
Reported sigma_z is compression positive (-sigma_zz).
"""
import json
import math
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq

E_MOD = 20000.0   # kPa
NU = 0.3
Q_LOAD = 100.0    # kPa
A_RAD = 1.0       # m


def graded_coords(start, end, n, first_step):
    """Coordinates from start to end with n geometric elements, first step given."""
    if abs((end - start) - n * first_step) < 1e-12:
        return np.linspace(start, end, n + 1)
    total = end - start
    if first_step * n > total:
        first_step = total / n

    def err(g):
        if abs(g - 1.0) < 1e-12:
            return first_step * n - total
        return first_step * (g**n - 1.0) / (g - 1.0) - total

    # bracket growth factor > 1
    lo, hi = 1.0 + 1e-9, 1.2
    while err(hi) < 0:
        hi *= 1.2
        if hi > 1e6:
            break
    g = brentq(err, lo, hi)
    steps = first_step * g ** np.arange(n)
    steps *= total / steps.sum()
    coords = start + np.concatenate(([0.0], np.cumsum(steps)))
    coords[-1] = end
    return coords


def make_mesh(R, H, nr_in, nr_out, nz_top, nz_bot):
    # radial: uniform 0..a, graded a..R
    r1 = np.linspace(0.0, A_RAD, nr_in + 1)
    r2 = graded_coords(A_RAD, R, nr_out, (A_RAD / nr_in))
    r = np.concatenate([r1, r2[1:]])
    # depth d=-z: uniform 0..2 (so nodes at 1 and 2), graded 2..H
    d1 = np.linspace(0.0, 2.0, nz_top + 1)
    d2 = graded_coords(2.0, H, nz_bot, 2.0 / nz_top)
    d = np.concatenate([d1, d2[1:]])
    z = -d
    return r, z


def q4_shape(xi, eta):
    N = 0.25 * np.array([
        (1 - xi) * (1 - eta),
        (1 + xi) * (1 - eta),
        (1 + xi) * (1 + eta),
        (1 - xi) * (1 + eta),
    ])
    dN_dxi = 0.25 * np.array([
        -(1 - eta), (1 - eta), (1 + eta), -(1 + eta)
    ])
    dN_deta = 0.25 * np.array([
        -(1 - xi), -(1 + xi), (1 + xi), (1 - xi)
    ])
    return N, dN_dxi, dN_deta


def gauss_1d(n=3):
    if n == 2:
        x = np.array([-1.0, 1.0]) / math.sqrt(3.0)
        w = np.array([1.0, 1.0])
    elif n == 3:
        x = np.array([-math.sqrt(3.0 / 5.0), 0.0, math.sqrt(3.0 / 5.0)])
        w = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
    else:
        raise ValueError(n)
    return x, w


def solve_mesh(R, H, nr_in, nr_out, nz_top, nz_bot, verbose=True):
    r, z = make_mesh(R, H, nr_in, nr_out, nz_top, nz_bot)
    nr = len(r)
    nz = len(z)
    nnode = nr * nz
    nelem = (nr - 1) * (nz - 1)

    lam = E_MOD * NU / ((1 + NU) * (1 - 2 * NU))
    mu = E_MOD / (2 * (1 + NU))
    D = np.array([
        [lam + 2 * mu, lam, lam, 0.0],
        [lam, lam + 2 * mu, lam, 0.0],
        [lam, lam, lam + 2 * mu, 0.0],
        [0.0, 0.0, 0.0, mu],
    ])

    gx, gw = gauss_1d(3)

    # Precompute shape data at GPs
    gp_data = []
    for xi, wx in zip(gx, gw):
        for eta, wy in zip(gx, gw):
            N, dNxi, dNeta = q4_shape(xi, eta)
            gp_data.append((xi, eta, N, dNxi, dNeta, wx * wy))

    # node numbering: j*nr + i
    def nid(i, j):
        return j * nr + i

    rows = []
    cols = []
    vals = []
    # element arrays vectorization somewhat via loop over elements (fine count ~20-40k)
    for j in range(nz - 1):
        for i in range(nr - 1):
            # nodes order: (i,j) top-left, (i+1,j) top-right, (i+1,j+1) bottom-right, (i,j+1) bottom-left
            nodes = np.array([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)])
            xy = np.column_stack((r[[i, i + 1, i + 1, i]], z[[j, j, j + 1, j + 1]]))
            x = xy[:, 0]
            zz = xy[:, 1]
            Ke = np.zeros((8, 8))
            for (xi, eta, N, dNxi, dNeta, w) in gp_data:
                J = np.array([
                    [np.dot(dNxi, x), np.dot(dNxi, zz)],
                    [np.dot(dNeta, x), np.dot(dNeta, zz)],
                ])
                detJ = J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0]
                invJ = np.linalg.inv(J)
                # derivatives wrt r,z for each node: [dN/dr; dN/dz] = invJ @ [dN/dxi; dN/deta]
                dN = invJ @ np.vstack((dNxi, dNeta))  # 2 x 4
                dNdr = dN[0]
                dNdz = dN[1]
                r_gp = np.dot(N, x)
                B = np.zeros((4, 8))
                for k in range(4):
                    B[0, 2 * k] = dNdr[k]
                    B[1, 2 * k + 1] = dNdz[k]
                    B[2, 2 * k] = N[k] / r_gp
                    B[3, 2 * k] = dNdz[k]
                    B[3, 2 * k + 1] = dNdr[k]
                Ke += w * abs(detJ) * r_gp * (B.T @ D @ B)
            dofs = np.empty(8, dtype=int)
            dofs[0::2] = 2 * nodes
            dofs[1::2] = 2 * nodes + 1
            rr, cc = np.meshgrid(dofs, dofs, indexing="ij")
            rows.append(rr.ravel())
            cols.append(cc.ravel())
            vals.append(Ke.ravel())

    rows = np.concatenate(rows)
    cols = np.concatenate(cols)
    vals = np.concatenate(vals)
    K = sp.coo_matrix((vals, (rows, cols)), shape=(2 * nnode, 2 * nnode)).tocsr()

    # Load vector: pressure q downward on z=0 (j=0), r in [0, a].
    # Consistent nodal load along each loaded top edge.
    f = np.zeros(2 * nnode)
    # find radial nodes with r <= A_RAD (within tolerance)
    for i in range(nr - 1):
        if r[i] >= A_RAD - 1e-12:
            break
        if r[i + 1] > A_RAD + 1e-12:
            break
        n0 = nid(i, 0)
        n1 = nid(i + 1, 0)
        r0, r1 = r[i], r[i + 1]
        # 1D linear shape along edge, 2-pt Gauss in s in [-1,1]
        fz = np.zeros(2)
        xs = np.array([-1 / math.sqrt(3), 1 / math.sqrt(3)])
        for s in xs:
            N0 = 0.5 * (1 - s)
            N1 = 0.5 * (1 + s)
            rg = N0 * r0 + N1 * r1
            jac = (r1 - r0) / 2.0
            fz[0] += rg * N0 * (-Q_LOAD) * jac
            fz[1] += rg * N1 * (-Q_LOAD) * jac
        f[2 * n0 + 1] += fz[0]
        f[2 * n1 + 1] += fz[1]

    # Boundary conditions
    fixed = np.zeros(2 * nnode, dtype=bool)
    # axis r=0: u_r = 0
    for j in range(nz):
        fixed[2 * nid(0, j)] = True
    # bottom z=-H: u_z = 0 (roller); also u_r = 0 at outer r=R
    for i in range(nr):
        fixed[2 * nid(i, nz - 1) + 1] = True
    for j in range(nz):
        fixed[2 * nid(nr - 1, j)] = True
    # Note: at r=0 bottom both fixed; fine.

    free = np.where(~fixed)[0]
    Kff = K[free][:, free]
    ff = f[free]
    if verbose:
        print(f"  mesh {nr}x{nz} nodes={nnode} elems={nelem} dofs={2*nnode} free={len(free)}", flush=True)
    u = np.zeros(2 * nnode)
    u[free] = spla.spsolve(Kff.tocsc(), ff)
    if verbose:
        print(f"  max |u_z| = {np.max(np.abs(u[1::2])):.6g} m", flush=True)

    # Stress evaluation at axis points z = -1, -2
    D4 = D

    def stress_at_axis_node(z_target):
        # find j such that z[j] == z_target (within tol)
        j = int(np.argmin(np.abs(z - z_target)))
        if abs(z[j] - z_target) > 1e-8:
            raise RuntimeError(f"z={z_target} not a grid node")
        stresses = []
        # adjacent elements: above (j-1) and below (j)
        for je in (j - 1, j):
            if je < 0 or je >= nz - 1:
                continue
            i = 0
            nodes = np.array([nid(i, je), nid(i + 1, je), nid(i + 1, je + 1), nid(i, je + 1)])
            xy = np.column_stack((r[[i, i + 1, i + 1, i]], z[[je, je, je + 1, je + 1]]))
            x = xy[:, 0]
            zz = xy[:, 1]
            # target local coords: r=0 -> node 0/3 side => xi=-1; eta from z
            xi = -1.0
            # z varies linearly with eta: z = N0*z0 + N3*z3 along xi=-1 => eta = (2*(z_target-zz_avg?))
            # solve eta using z coordinates of nodes 0 (eta=-1) and 3 (eta=+1)
            # at xi=-1: z = 0.5*(1-eta)*z0 + 0.5*(1+eta)*z3
            eta = (2.0 * (z_target - 0.5 * (zz[0] + zz[3]))) / (zz[3] - zz[0])
            N, dNxi, dNeta = q4_shape(xi, eta)
            J = np.array([
                [np.dot(dNxi, x), np.dot(dNxi, zz)],
                [np.dot(dNeta, x), np.dot(dNeta, zz)],
            ])
            invJ = np.linalg.inv(J)
            dN = invJ @ np.vstack((dNxi, dNeta))
            dNdr, dNdz = dN[0], dN[1]
            # displacements at element nodes
            ur = u[2 * nodes]
            uz = u[2 * nodes + 1]
            du_dr = np.dot(dNdr, ur)
            du_dz = np.dot(dNdz, ur)
            dw_dr = np.dot(dNdr, uz)
            dw_dz = np.dot(dNdz, uz)
            # at axis limit hoop strain = du_r/dr
            eps = np.array([du_dr, dw_dz, du_dr, du_dz + dw_dr])
            sig = D4 @ eps
            stresses.append(sig)
        return np.mean(np.array(stresses), axis=0)

    s1 = stress_at_axis_node(-1.0)
    s2 = stress_at_axis_node(-2.0)
    # compression positive
    return {
        "sigma_z_1m": float(-s1[1]),
        "sigma_z_2m": float(-s2[1]),
        "sig1_full": s1.tolist(),
        "sig2_full": s2.tolist(),
        "nnode": nnode,
        "nelem": nelem,
        "u_max": float(np.max(np.abs(u[1::2]))),
    }


if __name__ == "__main__":
    R = float(sys.argv[1]) if len(sys.argv) > 1 else 20.0
    H = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
    levels = {
        "coarse": (60, 40, 60, 40),
        "medium": (90, 55, 90, 55),
        "fine": (130, 75, 130, 75),
    }
    results = {}
    for name, (nri, nro, nzt, nzb) in levels.items():
        print(f"Running {name} R={R} H={H} ...", flush=True)
        res = solve_mesh(R, H, nri, nro, nzt, nzb)
        print(f"  sigma_z(1m)={res['sigma_z_1m']:.6f} kPa, sigma_z(2m)={res['sigma_z_2m']:.6f} kPa", flush=True)
        results[name] = res
    with open("output/fem_results.json", "w") as fh:
        json.dump({"R": R, "H": H, "results": results}, fh, indent=2)
