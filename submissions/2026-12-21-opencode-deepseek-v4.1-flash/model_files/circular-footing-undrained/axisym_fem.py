#!/usr/bin/env python3
"""Axisymmetric small-strain elastoplastic FE for undrained circular footing.

Tresca (Mohr-Coulomb phi=0) perfect plasticity, associative flow.
8-node serendipity quadrilaterals with 2x2 reduced Gauss integration.
Units: m, kPa, kN.
"""
import argparse, json, time, os
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

# ----------------------------- mesh ---------------------------------------
def graded_edges(a, b, n, ratio):
    """n elements from a to b, first uniform-ish then stretched by factor."""
    # simple geometric progression in step size
    if n <= 1:
        return np.array([a, b], float)
    if ratio == 1.0:
        return np.linspace(a, b, n + 1)
    # steps proportional to ratio**k, normalized to total length
    k = np.arange(n)
    s = ratio ** k
    s = s / s.sum() * (b - a)
    return np.concatenate([[a], a + np.cumsum(s)])


def make_mesh(R=1.0, B=8.0, H=8.0, nr_in=20, nr_out=18, ratio_r=1.12,
              nz_in=20, nz_out=18, ratio_z=1.12):
    # radial edges: 0 -> R (uniform) -> B (graded)
    r1 = np.linspace(0.0, R, nr_in + 1)
    r2 = graded_edges(R, B, nr_out, ratio_r)[1:]
    r_edges = np.concatenate([r1, r2])
    z_surf = -np.linspace(0.0, 1.0, nz_in + 1)[::-1]  # -1 ... 0
    if H > 1.0:
        # graded from -1 down to -H: steps increasing downward
        st = ratio_z ** np.arange(nz_out)
        st = st / st.sum() * (H - 1.0)
        z_deep = -1.0 - np.cumsum(st)  # -1-s1 ... -H
        z_edges = np.concatenate([z_deep[::-1], z_surf])  # -H ... -1 ... 0
    else:
        z_edges = np.linspace(-H, 0.0, nz_in + 1)
    nr = len(r_edges) - 1
    nz = len(z_edges) - 1

    # node id grid with Q8 nodes (skip element-centre odd,odd)
    ii = 2 * nr + 1
    jj = 2 * nz + 1
    node_id = -np.ones((ii, jj), dtype=int)
    coords = []
    cnt = 0
    for j in range(jj):
        # physical z at half-index j
        jz = j // 2
        zc = z_edges[jz] if j % 2 == 0 else 0.5 * (z_edges[jz] + z_edges[jz + 1])
        for i in range(ii):
            if (i % 2 == 1) and (j % 2 == 1):
                continue
            ir = i // 2
            rc = r_edges[ir] if i % 2 == 0 else 0.5 * (r_edges[ir] + r_edges[ir + 1])
            node_id[i, j] = cnt
            coords.append((rc, zc))
            cnt += 1
    coords = np.array(coords)
    nnode = cnt

    conn = []
    for j in range(nz):
        for i in range(nr):
            n1 = node_id[2 * i, 2 * j]
            n2 = node_id[2 * i + 2, 2 * j]
            n3 = node_id[2 * i + 2, 2 * j + 2]
            n4 = node_id[2 * i, 2 * j + 2]
            n5 = node_id[2 * i + 1, 2 * j]
            n6 = node_id[2 * i + 2, 2 * j + 1]
            n7 = node_id[2 * i + 1, 2 * j + 2]
            n8 = node_id[2 * i, 2 * j + 1]
            conn.append((n1, n2, n3, n4, n5, n6, n7, n8))
    conn = np.array(conn, dtype=int)
    return dict(coords=coords, conn=conn, r_edges=r_edges, z_edges=z_edges,
                nr=nr, nz=nz, nnode=nnode)


def geom_chain(length, h0, growth, max_n=200):
    """Distances from 0 to length with first step h0 and geometric growth."""
    d = []
    s = 0.0
    h = h0
    while s < length - 1e-12 and len(d) < max_n:
        hstep = min(h, length - s)
        d.append(hstep)
        s += hstep
        h *= growth
    d = np.array(d)
    return np.concatenate([[0.0], np.cumsum(d)])


def make_mesh_graded(R=1.0, B=20.0, H=20.0, h0=0.025, grow=1.18,
                     grow_left=1.10):
    # radial edges: 0 -> R (refined at R) and R -> B (geometric growth)
    dl = geom_chain(R, h0, grow_left)[::-1]  # distances from R backwards? wrong
    # build left: points from R backward with chain then reverse
    left = 1.0 - 0.0
    # distances from R leftward
    chain_left = geom_chain(R, h0, grow_left)
    # use h0 at R for interior as well? note grows away from R toward center
    r_left = R - chain_left[::-1]  # from 0 to R, last step h0 near R
    # ensure endpoints
    r_left[0] = 0.0
    r_left[-1] = R
    r_right = R + geom_chain(B - R, h0, grow)
    r_right[-1] = B
    r_edges = np.concatenate([r_left, r_right[1:]])

    # vertical: top z=0, downward geometric
    z_down = geom_chain(H, h0, grow)
    z_edges = -z_down[::-1]  # -H ... 0
    z_edges[0] = -H
    z_edges[-1] = 0.0

    nr = len(r_edges) - 1
    nz = len(z_edges) - 1

    # node id grid with Q8 nodes (skip element-centre odd,odd)
    ii = 2 * nr + 1
    jj = 2 * nz + 1
    node_id = -np.ones((ii, jj), dtype=int)
    coords = []
    cnt = 0
    for j in range(jj):
        jz = j // 2
        zc = z_edges[jz] if j % 2 == 0 else 0.5 * (z_edges[jz] + z_edges[jz + 1])
        for i in range(ii):
            if (i % 2 == 1) and (j % 2 == 1):
                continue
            ir = i // 2
            rc = r_edges[ir] if i % 2 == 0 else 0.5 * (r_edges[ir] + r_edges[ir + 1])
            node_id[i, j] = cnt
            coords.append((rc, zc))
            cnt += 1
    coords = np.array(coords)
    nnode = cnt
    conn = []
    for j in range(nz):
        for i in range(nr):
            n1 = node_id[2 * i, 2 * j]
            n2 = node_id[2 * i + 2, 2 * j]
            n3 = node_id[2 * i + 2, 2 * j + 2]
            n4 = node_id[2 * i, 2 * j + 2]
            n5 = node_id[2 * i + 1, 2 * j]
            n6 = node_id[2 * i + 2, 2 * j + 1]
            n7 = node_id[2 * i + 1, 2 * j + 2]
            n8 = node_id[2 * i, 2 * j + 1]
            conn.append((n1, n2, n3, n4, n5, n6, n7, n8))
    conn = np.array(conn, dtype=int)
    return dict(coords=coords, conn=conn, r_edges=r_edges, z_edges=z_edges,
                nr=nr, nz=nz, nnode=nnode)


# ---------------------- Q8 shape functions --------------------------------
def q8_shape(xi, eta):
    # nodes order: 4 corners CCW then mid-sides 5(1-2),6(2-3),7(3-4),8(4-1)
    N = np.zeros(8)
    dN = np.zeros((8, 2))  # d/dxi, d/deta
    corners = [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)]
    for a, (xi_a, eta_a) in enumerate(corners):
        xa, ea = xi_a, eta_a
        N[a] = 0.25 * (1 + xa * xi) * (1 + ea * eta) * (xa * xi + ea * eta - 1)
        dN[a, 0] = 0.25 * xa * (1 + ea * eta) * (2 * xa * xi + ea * eta)
        dN[a, 1] = 0.25 * ea * (1 + xa * xi) * (xa * xi + 2 * ea * eta)
    # midsides
    # node5 (0,-1)
    N[4] = 0.5 * (1 - xi * xi) * (1 - eta)
    dN[4, 0] = -xi * (1 - eta)
    dN[4, 1] = -0.5 * (1 - xi * xi)
    # node6 (1,0)
    N[5] = 0.5 * (1 + xi) * (1 - eta * eta)
    dN[5, 0] = 0.5 * (1 - eta * eta)
    dN[5, 1] = -eta * (1 + xi)
    # node7 (0,1)
    N[6] = 0.5 * (1 - xi * xi) * (1 + eta)
    dN[6, 0] = -xi * (1 + eta)
    dN[6, 1] = 0.5 * (1 - xi * xi)
    # node8 (-1,0)
    N[7] = 0.5 * (1 - xi) * (1 - eta * eta)
    dN[7, 0] = -0.5 * (1 - eta * eta)
    dN[7, 1] = -eta * (1 - xi)
    return N, dN


def precompute_B_full(mesh):
    """Q8 with full 3x3 Gauss integration (no B-bar)."""
    coords = mesh['coords']
    conn = mesh['conn']
    nel = conn.shape[0]
    gp = np.sqrt(3.0 / 5.0)
    pts = [-gp, 0.0, gp]
    wts = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0]
    qpts = [(xi, eta, wx * wy) for xi, wx in zip(pts, wts)
            for eta, wy in zip(pts, wts)]
    nq = len(qpts)
    B = np.zeros((nel, nq, 4, 16))
    w = np.zeros((nel, nq))
    xe = coords[conn[:, 0], 0]
    x1 = coords[conn[:, 1], 0]
    ye = coords[conn[:, 0], 1]
    y3 = coords[conn[:, 3], 1]
    dr = x1 - xe
    dz = y3 - ye
    rcen = 0.5 * (xe + x1)
    detJ = 0.25 * dr * dz
    for q, (xi, eta, wq) in enumerate(qpts):
        N, dN = q8_shape(xi, eta)
        rq = rcen + 0.5 * dr * xi
        dNdr = (2.0 / dr)[:, None] * dN[None, :, 0]
        dNdz = (2.0 / dz)[:, None] * dN[None, :, 1]
        for a in range(8):
            B[:, q, 0, 2 * a] = dNdr[:, a]
            B[:, q, 1, 2 * a + 1] = dNdz[:, a]
            B[:, q, 2, 2 * a] = N[a] / rq
            B[:, q, 3, 2 * a] = dNdz[:, a]
            B[:, q, 3, 2 * a + 1] = dNdr[:, a]
        w[:, q] = 2.0 * np.pi * rq * detJ * wq
    return B, w


def precompute_B_bar(mesh):
    """Q8 with 3x3 Gauss integration and B-bar (mean volumetric strain per element)."""
    coords = mesh['coords']
    conn = mesh['conn']
    nel = conn.shape[0]
    gp = np.sqrt(3.0 / 5.0)
    pts = [-gp, 0.0, gp]
    wts = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0]
    qpts = [(xi, eta, wx * wy) for xi, wx in zip(pts, wts)
            for eta, wy in zip(pts, wts)]
    nq = len(qpts)
    B = np.zeros((nel, nq, 4, 16))
    w = np.zeros((nel, nq))
    Bv_local = np.zeros((nel, nq, 16))
    xe = coords[conn[:, 0], 0]
    x1 = coords[conn[:, 1], 0]
    ye = coords[conn[:, 0], 1]
    y3 = coords[conn[:, 3], 1]
    dr = x1 - xe
    dz = y3 - ye
    rcen = 0.5 * (xe + x1)
    detJ = 0.25 * dr * dz
    for q, (xi, eta, wq) in enumerate(qpts):
        N, dN = q8_shape(xi, eta)
        rq = rcen + 0.5 * dr * xi
        dNdr = (2.0 / dr)[:, None] * dN[None, :, 0]
        dNdz = (2.0 / dz)[:, None] * dN[None, :, 1]
        for a in range(8):
            B[:, q, 0, 2 * a] = dNdr[:, a]
            B[:, q, 1, 2 * a + 1] = dNdz[:, a]
            B[:, q, 2, 2 * a] = N[a] / rq
            B[:, q, 3, 2 * a] = dNdz[:, a]
            B[:, q, 3, 2 * a + 1] = dNdr[:, a]
        w[:, q] = 2.0 * np.pi * rq * detJ * wq
        Bv_local[:, q, :] = B[:, q, 0, :] + B[:, q, 1, :] + B[:, q, 2, :]
    # element-averaged volumetric row
    vol = w.sum(axis=1)
    Bv_bar = (Bv_local * w[:, :, None]).sum(axis=1) / vol[:, None]
    # modify normal strain rows so volumetric part equals element mean
    for q in range(nq):
        diff = (Bv_bar - Bv_local[:, q, :]) / 3.0  # (nel,16)
        for row in range(3):
            B[:, q, row, :] += diff
    return B, w


def precompute_B(mesh):
    coords = mesh['coords']
    conn = mesh['conn']
    nel = conn.shape[0]
    g = 1.0 / np.sqrt(3.0)
    qpts = [(-g, -g), (g, -g), (g, g), (-g, g)]
    nq = 4
    B = np.zeros((nel, nq, 4, 16))
    w = np.zeros((nel, nq))
    for q, (xi, eta) in enumerate(qpts):
        N, dN = q8_shape(xi, eta)
        # rectangular element: derive dr,dz from corners
        xe = coords[conn[:, 0], 0]
        x1 = coords[conn[:, 1], 0]
        ye = coords[conn[:, 0], 1]
        y3 = coords[conn[:, 3], 1]
        dr = x1 - xe
        dz = y3 - ye
        rcen = 0.5 * (xe + x1)
        rq = rcen + 0.5 * dr * xi
        detJ = 0.25 * dr * dz
        # physical derivatives
        dNdr = (2.0 / dr)[:, None] * dN[None, :, 0]
        dNdz = (2.0 / dz)[:, None] * dN[None, :, 1]
        # B: (nel,4,16); dofs [u_r0,u_z0,u_r1,u_z1,...]
        for a in range(8):
            B[:, q, 0, 2 * a] = dNdr[:, a]
            B[:, q, 1, 2 * a + 1] = dNdz[:, a]
            B[:, q, 2, 2 * a] = N[a] / rq
            B[:, q, 3, 2 * a] = dNdz[:, a]
            B[:, q, 3, 2 * a + 1] = dNdr[:, a]
        w[:, q] = 2.0 * np.pi * rq * detJ  # Gauss weight 1*1 each
    return B, w


# ------------------------- constitutive -----------------------------------
def elastic_D(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    D = np.zeros((4, 4))
    D[0, 0] = D[1, 1] = D[2, 2] = lam + 2 * mu
    D[0, 1] = D[0, 2] = D[1, 0] = D[1, 2] = D[2, 0] = D[2, 1] = lam
    D[3, 3] = mu
    return D, lam, mu


def return_map(sig_tr, cu):
    """Vectorized exact return map onto Tresca prism in principal stress space.
    sig_tr: (n,4) [rr,zz,th,rz]. Returns (n,4).
    """
    n = sig_tr.shape[0]
    a = sig_tr[:, 0]
    c = sig_tr[:, 1]
    th = sig_tr[:, 2]
    b = sig_tr[:, 3]
    m2 = 0.5 * (a + c)
    dd = np.sqrt((0.5 * (a - c)) ** 2 + b * b)
    la = m2 + dd
    lb = m2 - dd
    lth = th
    smax = np.maximum(np.maximum(la, lb), lth)
    smin = np.minimum(np.minimum(la, lb), lth)
    outside = (smax - smin) > 2.0 * cu + 1e-10
    out = sig_tr.copy()
    if not np.any(outside):
        return out
    idx = np.where(outside)[0]
    # eigenvector angle for la in (r,z)
    theta = 0.5 * np.arctan2(2.0 * b[idx], a[idx] - c[idx])
    ca = np.cos(theta)
    sa = np.sin(theta)
    p0 = la[idx]
    p1 = lb[idx]
    p2 = lth[idx]
    m = (p0 + p1 + p2) / 3.0
    s0 = p0 - m
    s1 = p1 - m
    s2 = p2 - m
    x = (s0 - s1) / np.sqrt(2.0)
    y = (s0 + s1 - 2.0 * s2) / np.sqrt(6.0)
    # regular hexagon vertices in (x,y), circumradius sqrt(8/3)*cu
    Rv = np.sqrt(8.0 / 3.0) * cu
    ang = np.pi / 2.0 + np.arange(6) * np.pi / 3.0
    V = np.stack([Rv * np.cos(ang), Rv * np.sin(ang)], axis=1)  # (6,2)
    # project each point onto 6 edge segments
    P = np.stack([x, y], axis=1)  # (m,2)
    best_d2 = np.full(len(idx), np.inf)
    best_q = np.zeros((len(idx), 2))
    for e in range(6):
        A = V[e]
        Bv = V[(e + 1) % 6]
        d = Bv - A
        dd2 = np.dot(d, d)
        t = np.clip(((P - A) @ d) / dd2, 0.0, 1.0)
        C = A[None, :] + t[:, None] * d[None, :]
        d2 = np.sum((P - C) ** 2, axis=1)
        better = d2 < best_d2
        best_d2[better] = d2[better]
        best_q[better] = C[better]
    xp = best_q[:, 0]
    yp = best_q[:, 1]
    s0p = xp / np.sqrt(2.0) + yp / np.sqrt(6.0)
    s1p = -xp / np.sqrt(2.0) + yp / np.sqrt(6.0)
    s2p = -2.0 * yp / np.sqrt(6.0)
    p0p = m + s0p
    p1p = m + s1p
    p2p = m + s2p
    out_rr = p0p * ca * ca + p1p * sa * sa
    out_zz = p0p * sa * sa + p1p * ca * ca
    out_rz = (p0p - p1p) * ca * sa
    out_th = p2p
    out[idx, 0] = out_rr
    out[idx, 1] = out_zz
    out[idx, 2] = out_th
    out[idx, 3] = out_rz
    return out


def stress_and_tangent(sig_prev, deps, D, cu, compute_tan=True, h=1e-6):
    # elastic trial
    dsig = deps @ D.T
    sig_tr = sig_prev + dsig
    sig_new = return_map(sig_tr, cu)
    if not compute_tan:
        return sig_new, None
    n = deps.shape[0]
    Dtan = np.zeros((n, 4, 4))
    for k in range(4):
        deps_p = deps.copy()
        deps_p[:, k] += h
        sig_p = return_map(sig_prev + deps_p @ D.T, cu)
        Dtan[:, :, k] = (sig_p - sig_new) / h
    return sig_new, Dtan


# ------------------------- model / solver ---------------------------------
class Model:
    def __init__(self, mesh, E=10000.0, nu=0.49, cu=40.0, rough=False, bbar=False,
                 full=False):
        self.mesh = mesh
        self.coords = mesh['coords']
        self.conn = mesh['conn']
        self.nnode = mesh['nnode']
        self.ndof = 2 * self.nnode
        self.rough = rough
        self.cu = cu
        self.D, self.lam, self.mu = elastic_D(E, nu)
        if full:
            self.B, self.w = precompute_B_full(mesh)
        elif bbar:
            self.B, self.w = precompute_B_bar(mesh)
        else:
            self.B, self.w = precompute_B(mesh)
        self.nel = self.conn.shape[0]
        self.nq = self.B.shape[1]
        self.ngp = self.nel * self.nq
        self.Bflat = self.B.reshape(self.ngp, 4, 16)
        self.wflat = self.w.reshape(self.ngp)
        # element dofs (nel,16)
        eldofs = np.zeros((self.nel, 16), dtype=int)
        for a in range(8):
            eldofs[:, 2 * a] = 2 * self.conn[:, a]
            eldofs[:, 2 * a + 1] = 2 * self.conn[:, a] + 1
        self.eldofs = eldofs
        self.eldofs_flat = eldofs.reshape(-1)
        # sparse index arrays for assembly
        self.rows = np.repeat(eldofs[:, :, None], 16, axis=2).reshape(-1)
        self.cols = np.repeat(eldofs[:, None, :], 16, axis=1).reshape(-1)
        # Gauss point r maybe not needed
        self.eps_prev = np.zeros((self.ngp, 4))
        self.sig_prev = np.zeros((self.ngp, 4))
        self.setup_bc()
        self.U = np.zeros(self.ndof)

    def setup_bc(self):
        coords = self.coords
        r = coords[:, 0]
        z = coords[:, 1]
        R = 1.0
        B = r.max()
        H = -z.min()
        tol = 1e-9
        self.fixed = np.zeros(self.ndof, dtype=bool)
        self.fixed_val = np.zeros(self.ndof)
        # symmetry axis r=0: u_r=0
        axis = np.where(np.abs(r) < tol)[0]
        self.fixed[2 * axis] = True
        # outer boundary r=B: u_r=0
        outer = np.where(np.abs(r - B) < 1e-6)[0]
        self.fixed[2 * outer] = True
        # bottom z=-H: u_r=0 and u_z=0
        bot = np.where(np.abs(z + H) < 1e-6)[0]
        self.fixed[2 * bot] = True
        self.fixed[2 * bot + 1] = True
        # footing top r<=R, z=0
        surf = np.where(np.abs(z) < 1e-6)[0]
        foot = surf[r[surf] <= R + 1e-6]
        self.foot_nodes = foot
        self.foot_vertical = 2 * foot + 1
        self.fixed[self.foot_vertical] = True
        if self.rough:
            self.fixed[2 * foot] = True
        self.foot_area = np.pi * R * R
        # choose free dofs
        self.free = np.where(~self.fixed)[0]

    def strain_from_U(self, U):
        Uel = U[self.eldofs]  # (nel,16)
        eps = np.einsum('eqia,ea->eqi', self.B, Uel)  # (nel,nq,4)
        return eps.reshape(self.ngp, 4)

    def assemble_internal_and_tangent(self, U, sig_prev, eps_prev, compute_tan=True):
        deps = self.strain_from_U(U) - eps_prev
        sig_new, Dtan = stress_and_tangent(sig_prev, deps, self.D, self.cu,
                                           compute_tan=compute_tan)
        # internal force
        fe_gp = np.einsum('gia,gi,g->ga', self.Bflat, sig_new, self.wflat)
        fe = fe_gp.reshape(self.nel, self.nq, 16).sum(axis=1)
        fint = np.zeros(self.ndof)
        np.add.at(fint, self.eldofs.ravel(), fe.ravel())
        if not compute_tan:
            return fint, None, sig_new
        # tangent
        # Dtan (ngp,4,4)
        Kg = np.einsum('gia,gij,gjb,g->gab', self.Bflat, Dtan, self.Bflat, self.wflat)
        Ke = Kg.reshape(self.nel, self.nq, 16, 16).sum(axis=1)  # (nel,16,16)
        data = Ke.reshape(-1)
        K = coo_matrix((data, (self.rows, self.cols)),
                       shape=(self.ndof, self.ndof)).tocsr()
        return fint, K, sig_new

    def solve_step(self, U_target, sig_prev, eps_prev, maxit=25, tol=1e-5, verbose=True):
        U = U_target.copy()
        fint, K, sig_new = self.assemble_internal_and_tangent(
            U, sig_prev, eps_prev, compute_tan=True)
        res = fint[self.free]
        rnorm = np.linalg.norm(res)
        scale = max(np.linalg.norm(fint), 1.0)
        if verbose:
            print(f"    newton 0: |R|={rnorm:.4e}")
        for it in range(1, maxit + 1):
            if rnorm <= tol * scale:
                break
            Kff = K[self.free][:, self.free]
            dU = np.zeros(self.ndof)
            try:
                dU[self.free] = spsolve(Kff, -res)
            except Exception as e:
                print("   spsolve failed", e)
                return None, None, None, False
            if not np.all(np.isfinite(dU[self.free])):
                print("   non-finite dU")
                return None, None, None, False
            # simple line search
            alpha = 1.0
            accepted = False
            for ls in range(6):
                U_try = U + alpha * dU
                # keep fixed values exactly (dU fixed is zero because target already set)
                fint_try, K_try, sig_try = self.assemble_internal_and_tangent(
                    U_try, sig_prev, eps_prev, compute_tan=(ls == 0))
                res_try = fint_try[self.free]
                rn_try = np.linalg.norm(res_try)
                if rn_try < rnorm * 1.02 or alpha < 0.02:
                    U = U_try
                    fint, res, rnorm, sig_new = fint_try, res_try, rn_try, sig_try
                    accepted = True
                    if alpha == 1.0:
                        # need tangent at accepted point
                        if ls == 0:
                            K = K_try
                        else:
                            fint, K, sig_new = self.assemble_internal_and_tangent(
                                U, sig_prev, eps_prev, compute_tan=True)
                            res = fint[self.free]
                            rnorm = np.linalg.norm(res)
                    else:
                        fint, K, sig_new = self.assemble_internal_and_tangent(
                            U, sig_prev, eps_prev, compute_tan=True)
                        res = fint[self.free]
                        rnorm = np.linalg.norm(res)
                    break
                alpha *= 0.5
            if not accepted:
                if verbose:
                    print("    line search failed")
                return None, None, None, False
            if verbose:
                print(f"    newton {it}: |R|={rnorm:.4e} alpha={alpha:g}")
        else:
            if rnorm > tol * scale:
                print(f"    NOT converged: {rnorm:.4e} > {tol*scale:.4e}")
                return None, None, None, False
        # recompute tangent not needed; return converged fint/sig
        eps_new = self.strain_from_U(U)
        # reactions on footing vertical dofs
        Rz = fint[self.foot_vertical].sum()
        q = -Rz / self.foot_area
        return U, sig_new, eps_new, q, fint

    def run(self, delta_max=0.25, ddelta=0.01, tol=1e-5, verbose=True):
        U = np.zeros(self.ndof)
        sig_prev = np.zeros((self.ngp, 4))
        eps_prev = np.zeros((self.ngp, 4))
        # history
        delta = 0.0
        target = 0.0
        results = []
        step = 0
        ddelta_cur = ddelta
        while delta < delta_max - 1e-12:
            d = min(ddelta_cur, delta_max - delta)
            target = delta + d
            U_target = U.copy()
            # prescribed footing vertical displacement = -target
            U_target[self.foot_vertical] = -target
            # keep all other fixed values zero (already)
            if verbose:
                print(f" step {step+1}: delta={target:.4f}")
            t0 = time.time()
            out = self.solve_step(U_target, sig_prev, eps_prev,
                                  maxit=25, tol=tol, verbose=verbose)
            if out[0] is None:
                if verbose:
                    print(f"   reducing step from {ddelta_cur:.4f}")
                ddelta_cur *= 0.5
                if ddelta_cur < 1e-5:
                    print("step too small, stop")
                    break
                continue
            U, sig_new, eps_new, q, fint = out
            sig_prev = sig_new
            eps_prev = eps_new
            delta = target
            results.append((delta, q))
            if verbose:
                print(f"   -> q={q:.4f} kPa, time={time.time()-t0:.2f}s")
            step += 1
            # allow step growth after success
            if ddelta_cur < ddelta and step % 3 == 0:
                ddelta_cur = min(ddelta, ddelta_cur * 1.5)
        return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--rough', action='store_true')
    ap.add_argument('--nr_in', type=int, default=20)
    ap.add_argument('--nr_out', type=int, default=15)
    ap.add_argument('--nz_in', type=int, default=20)
    ap.add_argument('--nz_out', type=int, default=15)
    ap.add_argument('--B', type=float, default=8.0)
    ap.add_argument('--H', type=float, default=8.0)
    ap.add_argument('--ratio', type=float, default=1.12)
    ap.add_argument('--delta_max', type=float, default=0.25)
    ap.add_argument('--ddelta', type=float, default=0.01)
    ap.add_argument('--out', type=str, default='')
    ap.add_argument('--mesh', type=str, default='graded')
    ap.add_argument('--bbar', action='store_true')
    ap.add_argument('--full', action='store_true')
    ap.add_argument('--h0', type=float, default=0.025)
    ap.add_argument('--grow', type=float, default=1.18)
    ap.add_argument('--grow_left', type=float, default=1.10)
    args = ap.parse_args()
    t0 = time.time()
    if args.mesh == 'graded':
        mesh = make_mesh_graded(R=1.0, B=args.B, H=args.H,
                                h0=args.h0, grow=args.grow,
                                grow_left=args.grow_left)
    else:
        mesh = make_mesh(R=1.0, B=args.B, H=args.H,
                         nr_in=args.nr_in, nr_out=args.nr_out, ratio_r=args.ratio,
                         nz_in=args.nz_in, nz_out=args.nz_out, ratio_z=args.ratio)
    print(f"mesh: nr={mesh['nr']} nz={mesh['nz']} nnode={mesh['nnode']} ndof={2*mesh['nnode']}")
    model = Model(mesh, rough=args.rough, bbar=args.bbar, full=args.full)
    res = model.run(delta_max=args.delta_max, ddelta=args.ddelta)
    name = 'rough' if args.rough else 'smooth'
    arr = np.array(res)
    if len(res):
        print(f"FINAL {name}: q at last={arr[-1,1]:.3f} kPa, max={arr[:,1].max():.3f}")
        if args.out:
            np.savetxt(args.out, arr, header='delta q_kPa')
    print(f"total time {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
