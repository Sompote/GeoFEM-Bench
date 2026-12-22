#!/usr/bin/env python3
"""Axisymmetric Q4 finite-element analysis of a flexible circular surface load
on an elastic half-space.  Self-contained (numpy + scipy only)."""
import json
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def graded_1d(breaks, n_uniform, n_geom, R):
    """Nodes from 0 to R.  Uniform subdivision of each breakpoint interval
    (last breakpoint to be given as start of geometric zone), then geometric
    stretching from breaks[-1] to R."""
    parts = []
    # uniform from breaks[0] to breaks[-1]
    for a, b, n in zip(breaks[:-1], breaks[1:], n_uniform):
        parts.append(np.linspace(a, b, n, endpoint=False))
    a = breaks[-1]
    # geometric spacing from a to R: find ratio q for n_geom steps with first
    # spacing near the uniform spacing used just before a
    h0 = (breaks[-1] - breaks[-2]) / n_uniform[-1]
    L = R - a
    # solve h0*(q^n - 1)/(q - 1) = L for q via bisection (q>1)
    lo, hi = 1.0 + 1e-9, 2.0
    for _ in range(100):
        q = 0.5 * (lo + hi)
        if q == 1.0:
            s = h0 * n_geom
        else:
            s = h0 * (q**n_geom - 1.0) / (q - 1.0)
        if s < L:
            lo = q
        else:
            hi = q
    q = 0.5 * (lo + hi)
    steps = h0 * q**np.arange(n_geom)
    # rescale to hit L exactly (tiny correction)
    steps *= L / steps.sum()
    nodes = a + np.concatenate(([0.0], np.cumsum(steps)))
    return np.concatenate(parts + [nodes])


def solve_axisymmetric(R, D, nr_fine=40, nz_fine=40, nr_geom=50, nz_geom=50,
                       q=100.0, E=20000.0, nu=0.3, a=1.0, r_fine=2.0,
                       top="pressure"):
    """R: outer radius, D: depth. Coordinates r in [0,R], z in [0,D] downward."""
    # radial grid with exact nodes at r=0, a, r_fine
    r0 = np.linspace(0.0, a, nr_fine + 1, endpoint=False)
    r1 = np.linspace(a, r_fine, nr_fine, endpoint=False)
    # geometric from r_fine to R
    r = graded_1d([0.0, a, r_fine], [nr_fine, nr_fine], nr_geom, R)
    # vertical grid: fine uniform 0..r_fine then geometric to D
    z = graded_1d([0.0, a, r_fine], [nz_fine, nz_fine], nz_geom, D)
    # remove duplicated points created by grading reconstruction
    r = np.unique(np.round(r, 10))
    z = np.unique(np.round(z, 10))

    nr, nz = len(r) - 1, len(z) - 1
    nn = (nr + 1) * (nz + 1)

    def nid(i, j):
        return j * (nr + 1) + i

    # element connectivity (counter-clockwise in r-z plane)
    ii, jj = np.meshgrid(np.arange(nr), np.arange(nz), indexing="ij")
    ii = ii.ravel(); jj = jj.ravel()
    n1 = nid(ii, jj)          # (r_i,   z_j)
    n2 = nid(ii + 1, jj)      # (r_i+1, z_j)
    n3 = nid(ii + 1, jj + 1)  # (r_i+1, z_j+1)
    n4 = nid(ii, jj + 1)      # (r_i,   z_j+1)
    elem = np.stack([n1, n2, n3, n4], axis=1)  # (nel,4)

    # nodal coordinates in nid(i,j) = j*(nr+1)+i ordering
    rr = np.tile(r, nz + 1)
    zz = np.repeat(z, nr + 1)
    coords = np.stack([rr, zz], axis=1)

    # material
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    Dm = np.array([
        [lam + 2 * mu, lam, lam, 0.0],
        [lam, lam + 2 * mu, lam, 0.0],
        [lam, lam, lam + 2 * mu, 0.0],
        [0.0, 0.0, 0.0, mu],
    ])

    # Q4 shape functions on [-1,1]^2
    gp = [-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)]
    N_all, dNdr_all, dNdz_all, w_all = [], [], [], []
    for xi in gp:
        for eta in gp:
            N = 0.25 * np.array([(1 - xi) * (1 - eta), (1 + xi) * (1 - eta),
                                 (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
            dNdxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
            dNdeta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
            N_all.append(N); dNdr_all.append(dNdxi); dNdz_all.append(dNdeta)
            w_all.append(1.0)
    N_all = np.array(N_all)        # (4,4)
    dNdr_all = np.array(dNdr_all)
    dNdz_all = np.array(dNdz_all)

    nel = elem.shape[0]
    Ke = np.zeros((nel, 8, 8))
    # nodal coords of each element
    xe = coords[elem]  # (nel,4,2)
    for g in range(4):
        N = N_all[g]; dxi = dNdr_all[g]; deta = dNdz_all[g]
        # Jacobian of mapping (r,z) from (xi,eta)
        # J = [[dr/dxi, dz/dxi],[dr/deta, dz/deta]]
        drdxi = xe[:, :, 0] @ dxi
        dzdxi = xe[:, :, 1] @ dxi
        drdeta = xe[:, :, 0] @ deta
        dzdeta = xe[:, :, 1] @ deta
        detJ = drdxi * dzdeta - drdeta * dzdxi
        # inverse Jacobian terms: dN/dr = (dN/dxi*dzdeta - dN/deta*dzdxi)/detJ
        dNdr = ((np.outer(dxi, dzdeta) - np.outer(deta, dzdxi)) / detJ[None, :]).T
        dNdz = ((-np.outer(dxi, drdeta) + np.outer(deta, drdxi)) / detJ[None, :]).T
        Nmat = np.broadcast_to(N, (nel, 4))
        r_gp = (xe[:, :, 0] * Nmat).sum(axis=1)
        # r_gp > 0 because Gauss points are interior to elements; element 0 has
        # r in (0, dr), Gauss points at >0 so fine.
        B = np.zeros((nel, 4, 8))
        B[:, 0, 0::2] = dNdr
        B[:, 1, 1::2] = dNdz
        B[:, 2, 0::2] = Nmat / r_gp[:, None]
        B[:, 3, 0::2] = dNdz
        B[:, 3, 1::2] = dNdr
        # Ke += B^T D B * r * detJ (2*pi factor common to K and f, drop)
        DB = np.einsum("ij,ejk->eik", Dm, B)
        wt = r_gp * detJ
        Ke += np.einsum("eji,ejk,e->eik", B, DB, wt)

    # assemble sparse matrix
    edof = np.zeros((nel, 8), dtype=int)
    for k in range(4):
        edof[:, 2 * k] = 2 * elem[:, k]
        edof[:, 2 * k + 1] = 2 * elem[:, k] + 1
    rows = np.repeat(edof, 8, axis=1).ravel()
    cols = np.tile(edof, (1, 8)).ravel()
    K = coo_matrix((Ke.ravel(), (rows, cols)), shape=(2 * nn, 2 * nn)).tocsr()

    # load vector: uniform pressure q downward (+z) on top surface z=0, r<=a.
    # Integrate along top element edges with 2-pt Gauss using shape functions
    # of the 1-D edge (same as Q4 edge at eta=-1 where z=0).
    f = np.zeros(2 * nn)
    top_elems = np.where(np.isclose(coords[elem, 1].min(axis=1), 0.0))[0]
    # top edges connect local nodes 0 (r_i,z=0) and 1 (r_i+1,z=0)
    for e in top_elems:
        xa = coords[elem[e, 0]][0]
        xb = coords[elem[e, 1]][0]
        if xa >= a - 1e-12:
            continue
        # clip edge to [0,a] (edges align with r=a, but be general)
        rlo, rhi = xa, min(xb, a)
        if rhi <= rlo:
            continue
        # 2-point Gauss on [rlo, rhi]
        gp1 = np.array([-1/np.sqrt(3), 1/np.sqrt(3)])
        length = rhi - rlo
        for xi in gp1:
            rq = 0.5 * (rlo + rhi) + 0.5 * length * xi
            # local coordinate along edge from node0 to node1
            t = (rq - xa) / (xb - xa)
            Nedge = np.array([1 - t, t])
            wq = 0.5 * length
            # traction q in z direction, integrate q*N*r dr (drop 2pi)
            f[2 * elem[e, 0] + 1] += q * Nedge[0] * rq * wq
            f[2 * elem[e, 1] + 1] += q * Nedge[1] * rq * wq

    # Dirichlet BCs: u_r=0 on axis r=0 (symmetry); far boundaries:
    # u_r=0 at r=R (roller), u_z=0 at bottom z=D (roller).  For very large
    # domain these behave like the far field 1/r decay; fixed alternative
    # tested separately.
    fixed = []
    # axis nodes i=0: fix u_r
    for j in range(nz + 1):
        fixed.append(2 * nid(0, j))
    # outer boundary i=nr: fix u_r
    for j in range(nz + 1):
        fixed.append(2 * nid(nr, j))
    # bottom j=nz: fix u_z (and optionally u_r? roller leaves u_r free)
    for i in range(nr + 1):
        fixed.append(2 * nid(i, nz) + 1)
    fixed = np.unique(fixed)
    free = np.setdiff1d(np.arange(2 * nn), fixed)
    u = np.zeros(2 * nn)
    u[free] = spsolve(K[free][:, free].tocsc(), f[free])

    # find centre (r=0,z=0) and edge (r=1,z=0) nodes
    ic = np.argmin(np.abs(r - 0.0))
    ie = np.argmin(np.abs(r - a))
    j0 = 0
    w_centre = u[2 * nid(ic, j0) + 1]
    w_edge = u[2 * nid(ie, j0) + 1]
    return dict(w_centre=w_centre, w_edge=w_edge, nr=nr, nz=nz,
                nnodes=nn, nelem=nel, r=r, z=z, u=u, elem=elem, coords=coords)


if __name__ == "__main__":
    # quick self-test on a modest mesh
    res = solve_axisymmetric(R=100.0, D=100.0, nr_fine=20, nz_fine=20,
                             nr_geom=40, nz_geom=40)
    print("centre mm", res["w_centre"] * 1000)
    print("edge   mm", res["w_edge"] * 1000)
    print("nodes", res["nnodes"], "elements", res["nelem"])
