#!/usr/bin/env python3
"""
2D plane-strain elastoplastic finite-element analysis of a smooth rigid strip
footing on a weightless Tresca clay (Prandtl problem).

Units: kN, m, kPa.
Element: bilinear Q4 with B-bar (mean volumetric strain) to avoid volumetric
locking at nu = 0.49.
Material: 3D isotropic elasticity + associated perfect Tresca plasticity
(return mapping by projection onto the Tresca hexagon in deviatoric
principal stress space).
"""
import argparse
import json
import os
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# ----------------------------------------------------------------------------
# Mesh
# ----------------------------------------------------------------------------
def graded_nodes(a, b, n, ratio, cluster_at_end=True):
    """n elements from a to b, element sizes geometric with factor ratio.

    If cluster_at_end, small elements near b (sizes grow by ratio>1 from a to b
    means big at a, small at b if ratio<1).  We just generate increments
    a0, a0*r, ... and scale to sum to b-a.
    """
    r = ratio
    if abs(r - 1.0) < 1e-12:
        inc = np.full(n, (b - a) / n)
    else:
        factors = r ** np.arange(n)
        inc = (b - a) * factors / factors.sum()
    xs = a + np.concatenate(([0.0], np.cumsum(inc)))
    xs[-1] = b
    return xs


def make_mesh(Lx, Ly, nx1, nx2, ny, rx1, rx2, ry):
    """Structured tensor-product quad mesh of half domain [0,Lx] x [0,Ly].

    x=1 is a mesh line (footing edge).
    [0,1] segment uses ratio rx1 (rx1<1 -> fine near x=1).
    [1,Lx] segment uses ratio rx2 (rx2>1 -> fine near x=1).
    y from 0 to Ly uses ry>1 (fine at surface).
    """
    x_left = graded_nodes(0.0, 1.0, nx1, rx1)
    x_right = graded_nodes(1.0, Lx, nx2, rx2)
    xs = np.concatenate((x_left[:-1], x_right))
    ys = graded_nodes(0.0, Ly, ny, ry)
    nx = len(xs) - 1
    ny_e = len(ys) - 1
    nxn = len(xs)
    nyn = len(ys)

    # node numbering iy*nxn + ix
    X, Y = np.meshgrid(xs, ys)
    X = X.ravel()
    Y = Y.ravel()
    # element connectivity [bl, br, tr, tl]
    ix = np.arange(nx)
    iy = np.arange(ny_e)
    IX, IY = np.meshgrid(ix, iy)
    IX = IX.ravel()
    IY = IY.ravel()
    bl = IY * nxn + IX
    br = bl + 1
    tr = br + nxn
    tl = bl + nxn
    conn = np.stack((bl, br, tr, tl), axis=1)
    return X, Y, conn, xs, ys


# ----------------------------------------------------------------------------
# FE preprocessing: shape functions, B matrices
# ----------------------------------------------------------------------------
def preprocess(Xn, Yn, conn):
    Ne = conn.shape[0]
    # 2x2 Gauss
    gp = 1.0 / np.sqrt(3.0)
    gpts = [(-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp)]
    wgp = np.ones(4)
    # shape funcs at node order bl,br,tr,tl = (-,-),(+,-),(+,+),(-,+)
    # dN/dxi, dN/deta for each gp
    dNxi = np.zeros((4, 4))
    dNeta = np.zeros((4, 4))
    for g, (xi, eta) in enumerate(gpts):
        dNxi[g] = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
        dNeta[g] = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])

    xe = Xn[conn]  # (Ne,4)
    ye = Yn[conn]
    Bstd = np.zeros((Ne, 4, 3, 8))
    detJ = np.zeros((Ne, 4))
    for g in range(4):
        # J = [[x_xi, y_xi],[x_eta,y_eta]]
        xxi = xe @ dNxi[g]
        yxi = ye @ dNxi[g]
        xeta = xe @ dNeta[g]
        yeta = ye @ dNeta[g]
        det = xxi * yeta - yxi * xeta
        detJ[:, g] = det
        Nx = (yeta[:, None] * dNxi[g][None, :] - yxi[:, None] * dNeta[g][None, :]) / det[:, None]
        Ny = (-xeta[:, None] * dNxi[g][None, :] + xxi[:, None] * dNeta[g][None, :]) / det[:, None]
        # engineering B
        B = np.zeros((Ne, 3, 8))
        for j in range(4):
            B[:, 0, 2 * j] = Nx[:, j]
            B[:, 1, 2 * j + 1] = Ny[:, j]
            B[:, 2, 2 * j] = Ny[:, j]
            B[:, 2, 2 * j + 1] = Nx[:, j]
        # Mandel B: rows [exx, eyy, sqrt2 exy]
        Bm = B.copy()
        Bm[:, 2, :] /= np.sqrt(2.0)
        Bstd[:, g] = Bm

    wdet = detJ * wgp[None, :]
    # element-average volumetric row Bvol_bar = <Bvol> over element
    Bvol = Bstd[:, :, 0, :] + Bstd[:, :, 1, :]  # (Ne,4,8)
    area = wdet.sum(axis=1)
    Bvol_bar = np.einsum('eg,egj->ej', wdet, Bvol) / area[:, None]  # (Ne,8)

    Beff = Bstd.copy()
    row0 = 0.5 * (Bstd[:, :, 0, :] - Bstd[:, :, 1, :]) + 0.5 * Bvol_bar[:, None, :]
    row1 = -row0 + Bvol_bar[:, None, :]
    # check row0+row1=Bvol_bar; row1 = 0.5*(row1std-row0std)+0.5Bbar = Bbar - row0
    Beff[:, :, 0, :] = row0
    Beff[:, :, 1, :] = row1

    return Beff, wdet, area


# ----------------------------------------------------------------------------
# Tresca return mapping (Mandel 4-vector: xx, yy, zz, sqrt2*xy)
# ----------------------------------------------------------------------------
def tresca_return_map(sig_tr, cu, E, nu, need_tangent=True):
    """Return mapping for 3D stress state with szx=szy=0.

    sig_tr: (M,4) Mandel [sxx,syy,szz,sqrt2*sxy]
    Returns sig_new (M,4), C3_alg (M,3,3) tangent for in-plane strain
    [exx,eyy,sqrt2*exy] with ezz=0.
    """
    M = sig_tr.shape[0]
    G = E / (2.0 * (1.0 + nu))
    K = E / (3.0 * (1.0 - 2.0 * nu))
    sq2 = np.sqrt(2.0)
    sxx = sig_tr[:, 0]
    syy = sig_tr[:, 1]
    szz = sig_tr[:, 2]
    sxy = sig_tr[:, 3] / sq2

    mid = 0.5 * (sxx + syy)
    rad = np.sqrt((0.5 * (sxx - syy)) ** 2 + sxy ** 2)
    theta = 0.5 * np.arctan2(2.0 * sxy, sxx - syy)
    ct = np.cos(theta)
    st = np.sin(theta)
    lp = mid + rad
    lm = mid - rad
    # eigenvectors: lp -> (ct,st,0); lm -> (-st,ct,0); z -> (0,0,1)
    p = np.stack((lp, lm, szz), axis=1)
    vx = np.stack((ct, -st, np.zeros(M)), axis=1)
    vy = np.stack((st, ct, np.zeros(M)), axis=1)
    vz = np.stack((np.zeros(M), np.zeros(M), np.ones(M)), axis=1)
    order = np.argsort(-p, axis=1)
    p = np.take_along_axis(p, order, axis=1)
    vx = np.take_along_axis(vx, order, axis=1)
    vy = np.take_along_axis(vy, order, axis=1)
    vz = np.take_along_axis(vz, order, axis=1)

    meanp = p.mean(axis=1)
    s = p - meanp[:, None]
    dmax = s[:, 0] - s[:, 2]
    yield_stress = 2.0 * cu
    plastic = dmax > yield_stress + 1e-10 * max(1.0, yield_stress)

    s_new = s.copy()
    if np.any(plastic):
        sp = s[plastic]  # (Np,3), already roughly sorted
        Np = sp.shape[0]
        best_d = np.full(Np, np.inf)
        best_s = sp.copy()
        pairs = [(0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1)]
        tol_feas = 1e-6 * max(1.0, yield_stress)
        for (i, j) in pairs:
            num = sp[:, i] - sp[:, j] - yield_stress
            cand = sp.copy()
            cand[:, i] -= 0.5 * num
            cand[:, j] += 0.5 * num
            feas = (cand.max(axis=1) - cand.min(axis=1)) <= yield_stress + tol_feas
            d2 = np.sum((cand - sp) ** 2, axis=1)
            d2 = np.where(feas, d2, np.inf)
            upd = d2 < best_d
            best_d = np.where(upd, d2, best_d)
            best_s = np.where(upd[:, None], cand, best_s)
        # six vertices of the hexagon in deviatoric principal space
        verts = []
        for big in range(3):
            for sign in (1.0, -1.0):
                v = np.full(3, -sign * 2.0 / 3.0 * cu)
                v[big] = sign * 4.0 / 3.0 * cu
                verts.append(v)
        for v in verts:
            d2 = np.sum((sp - v[None, :]) ** 2, axis=1)
            upd = d2 < best_d
            best_d = np.where(upd, d2, best_d)
            best_s = np.where(upd[:, None], np.broadcast_to(v, sp.shape), best_s)
        s_new[plastic] = best_s

    p_new = s_new + meanp[:, None]

    # Reconstruct stress tensor for plastic points (elastic keep trial exactly)
    sig_new = sig_tr.copy()
    if np.any(plastic):
        pn = p_new[plastic]
        vxp = vx[plastic]
        vyp = vy[plastic]
        vzp = vz[plastic]
        sxx_n = np.sum(pn * vxp * vxp, axis=1)
        syy_n = np.sum(pn * vyp * vyp, axis=1)
        szz_n = np.sum(pn * vzp * vzp, axis=1)
        sxy_n = np.sum(pn * vxp * vyp, axis=1)
        sig_new[plastic, 0] = sxx_n
        sig_new[plastic, 1] = syy_n
        sig_new[plastic, 2] = szz_n
        sig_new[plastic, 3] = sq2 * sxy_n

    if not need_tangent:
        return sig_new, None

    if need_tangent:
        # ----- Consistent algorithmic tangent (spectral projection) -----
        # In the trial-stress eigenbasis:
        #   - diagonal perturbation mapping d p'_i = sum_j D_ij d lambda_j
        #   - off-diagonal mapping d sigma'_{ij} = f_ij d sigma_{ij} with
        #     f_ij = (s'_i - s'_j)/(lambda_i - lambda_j)
        # These include the rotation of eigenvectors (curvature of the Tresca
        # surface in stress space), giving quadratic Newton convergence.
        lam = K - 2.0 * G / 3.0
        # orthonormal matrix Q whose columns are sorted trial eigenvectors
        Q = np.empty((M, 3, 3))
        for k in range(3):
            Q[:, 0, k] = vx[:, k]
            Q[:, 1, k] = vy[:, k]
            Q[:, 2, k] = vz[:, k]

        Dmat = np.broadcast_to(np.eye(3), (M, 3, 3)).astype(float).copy()
        fmat = np.ones((M, 3, 3))
        if np.any(plastic):
            I = np.where(plastic)[0]
            p_tr = p[I]
            pn = p_new[I]
            sp = s_new[I]  # already p_new - meanp
            tol_v = 1e-4 * max(1.0, yield_stress)
            vertex = (np.abs(pn[:, 0] - pn[:, 1]) < tol_v) | (np.abs(pn[:, 1] - pn[:, 2]) < tol_v)
            Dface = np.array([[0.5, 0.0, 0.5], [0.0, 1.0, 0.0], [0.5, 0.0, 0.5]])
            Dvert = np.full((3, 3), 1.0 / 3.0)
            Dmat[I] = np.where(vertex[:, None, None], Dvert[None, :, :], Dface[None, :, :])

            def factor(num, gap):
                out = np.zeros_like(num)
                good = gap > 1e-8
                out[good] = num[good] / gap[good]
                # theoretically 0 <= f <= 1 for a projection operator
                return np.clip(out, 0.0, 1.0)

            g01 = p_tr[:, 0] - p_tr[:, 1]
            g02 = p_tr[:, 0] - p_tr[:, 2]
            g12 = p_tr[:, 1] - p_tr[:, 2]
            f01 = factor(sp[:, 0] - sp[:, 1], g01)
            f02 = factor(sp[:, 0] - sp[:, 2], g02)
            f12 = factor(sp[:, 1] - sp[:, 2], g12)
            fmat[I, 0, 1] = f01
            fmat[I, 1, 0] = f01
            fmat[I, 0, 2] = f02
            fmat[I, 2, 0] = f02
            fmat[I, 1, 2] = f12
            fmat[I, 2, 1] = f12

        # trial stress perturbation for each in-plane Mandel strain component
        # q3 = [exx, eyy, sqrt2*exy], with ezz = 0
        S = np.zeros((M, 3, 3, 3))  # (M, K strain comp, p, q)
        S[:, 0, 0, 0] = lam + 2.0 * G
        S[:, 0, 1, 1] = lam
        S[:, 0, 2, 2] = lam
        S[:, 1, 0, 0] = lam
        S[:, 1, 1, 1] = lam + 2.0 * G
        S[:, 1, 2, 2] = lam
        S[:, 2, 0, 1] = sq2 * G
        S[:, 2, 1, 0] = sq2 * G

        # rotate perturbations to eigenbasis
        Seig = np.einsum('mpa,mkpq,mqb->mkab', Q, S, Q)
        diag = np.stack((Seig[:, :, 0, 0], Seig[:, :, 1, 1], Seig[:, :, 2, 2]), axis=2)
        newdiag = np.einsum('mij,mkj->mki', Dmat, diag)
        Seig_p = Seig * fmat[:, None, :, :]
        Seig_p[:, :, 0, 0] = newdiag[:, :, 0]
        Seig_p[:, :, 1, 1] = newdiag[:, :, 1]
        Seig_p[:, :, 2, 2] = newdiag[:, :, 2]
        # rotate back to global axes
        Sprime = np.einsum('mpa,mkab,mqb->mkpq', Q, Seig_p, Q)
        C3 = np.empty((M, 3, 3))
        for k in range(3):
            C3[:, 0, k] = Sprime[:, k, 0, 0]
            C3[:, 1, k] = Sprime[:, k, 1, 1]
            C3[:, 2, k] = sq2 * Sprime[:, k, 0, 1]
    return sig_new, C3


# ----------------------------------------------------------------------------
# Model / solver
# ----------------------------------------------------------------------------
class FootingModel:
    def __init__(self, Lx, Ly, nx1, nx2, ny, rx1, rx2, ry, E=10000.0, nu=0.49, cu=50.0, reg_alpha=0.0):
        self.E = E
        self.nu = nu
        self.cu = cu
        self.G = E / (2.0 * (1.0 + nu))
        self.K = E / (3.0 * (1.0 - 2.0 * nu))
        self.lam = self.K - 2.0 * self.G / 3.0
        self.reg_alpha = reg_alpha
        self.C3_el = np.array([[self.lam + 2.0 * self.G, self.lam, 0.0],
                               [self.lam, self.lam + 2.0 * self.G, 0.0],
                               [0.0, 0.0, 2.0 * self.G]])
        self.Lx, self.Ly = Lx, Ly
        X, Y, conn, xs, ys = make_mesh(Lx, Ly, nx1, nx2, ny, rx1, rx2, ry)
        self.X = X
        self.Y = Y
        self.conn = conn
        self.xs = xs
        self.ys = ys
        self.Ne = conn.shape[0]
        self.Nn = X.shape[0]
        self.ndof = 2 * self.Nn
        self.Beff, self.wdet, self.area = preprocess(X, Y, conn)

        # element DOF indices (Ne,8)
        dof = np.zeros((self.Ne, 8), dtype=np.int64)
        dof[:, 0::2] = 2 * conn
        dof[:, 1::2] = 2 * conn + 1
        self.edof = dof
        self.ndof_active = self.ndof

        # boundary masks
        x = X
        y = Y
        tol = 1e-9
        self.footing_nodes = np.where((np.abs(y) < tol) & (x <= 1.0 + tol))[0]
        self.sym_nodes = np.where(np.abs(x) < tol)[0]
        self.right_nodes = np.where(np.abs(x - Lx) < tol)[0]
        self.bottom_nodes = np.where(np.abs(y - Ly) < tol)[0]

        fixed = np.zeros(self.ndof, dtype=bool)
        # symmetry x=0: ux=0
        fixed[2 * self.sym_nodes] = True
        # far right x=Lx: ux=0 (smooth vertical wall)
        fixed[2 * self.right_nodes] = True
        # bottom y=Ly: uy=0 (and ux already? bottom nodes not at x=0/Lx need ux=0 too
        # for smooth rigid base use both fixed at bottom)
        fixed[2 * self.bottom_nodes] = True
        fixed[2 * self.bottom_nodes + 1] = True
        # footing: uy prescribed; keep those DOFs separate as loaded
        load_dofs = 2 * self.footing_nodes + 1
        # note footing includes node at x=0 where ux fixed symmetry
        fixed[load_dofs] = True
        self.load_dofs = load_dofs
        self.fixed = fixed
        self.free = np.where(~fixed)[0]
        self.free_map = np.full(self.ndof, -1, dtype=np.int64)
        self.free_map[self.free] = np.arange(self.free.size)

        # Gauss point state
        self.M = self.Ne * 4
        self.sig = np.zeros((self.M, 4))
        self.qprev = np.zeros((self.Ne, 4, 3))
        self.d = np.zeros(self.ndof)
        self.uplift = 0.0

    def set_footing_disp(self, delta):
        """delta is downward settlement magnitude (positive)."""
        self.d[2 * self.footing_nodes + 1] = -delta

    def compute_state(self, d, qprev, sigprev, need_tangent=True):
        """Given total displacement d and committed history qprev/sigprev,
        compute strains, trial stresses, return-mapped stress and tangent."""
        de = d[self.edof]  # (Ne,8)
        q = np.einsum('egij,ej->egi', self.Beff, de)  # (Ne,4,3)
        dq = q - qprev  # (Ne,4,3)
        M = self.M
        qflat = q.reshape(M, 3)
        dqflat = dq.reshape(M, 3)
        sigprev_flat = sigprev.reshape(M, 4)
        # strain increment 4-vector with ezz=0
        de4 = np.zeros((M, 4))
        de4[:, 0] = dqflat[:, 0]
        de4[:, 1] = dqflat[:, 1]
        de4[:, 3] = dqflat[:, 2]
        # trial stress = prev + C_el : de4
        tr = de4[:, 0] + de4[:, 1]  # trace (ezz=0)
        sig_tr = sigprev_flat.copy()
        sig_tr[:, 0] += 2.0 * self.G * de4[:, 0] + self.lam * tr
        sig_tr[:, 1] += 2.0 * self.G * de4[:, 1] + self.lam * tr
        sig_tr[:, 2] += self.lam * tr
        sig_tr[:, 3] += 2.0 * self.G * de4[:, 3]

        sig_new, C3 = tresca_return_map(sig_tr, self.cu, self.E, self.nu, need_tangent)
        if need_tangent and self.reg_alpha > 0.0:
            C3 = (1.0 - self.reg_alpha) * C3 + self.reg_alpha * self.C3_el[None, :, :]
        return q, sig_new, C3

    def assemble(self, sig_new, C3):
        Ne = self.Ne
        M = self.M
        # internal force
        p3 = sig_new[:, [0, 1, 3]].reshape(Ne, 4, 3)
        f_e = np.einsum('egcj,egc,eg->ej', self.Beff, p3, self.wdet)
        f_int = np.bincount(self.edof.ravel(), weights=f_e.ravel(), minlength=self.ndof)

        if C3 is None:
            return f_int, None
        # tangent stiffness
        CB = np.einsum('egcd,egdj->egcj', C3.reshape(Ne, 4, 3, 3), self.Beff)
        Ke = np.einsum('egci,egcj,eg->eij', self.Beff, CB, self.wdet)
        rows = np.repeat(self.edof[:, :, None], 8, axis=2).ravel()
        cols = np.repeat(self.edof[:, None, :], 8, axis=1).ravel()
        vals = Ke.ravel()
        K = sp.coo_matrix((vals, (rows, cols)), shape=(self.ndof, self.ndof)).tocsc()
        return f_int, K

    def solve_step(self, delta_new, max_iter=25, tol=1e-6, verbose=False):
        self.set_footing_disp(delta_new)
        d_try = self.d.copy()
        qprev = self.qprev
        sigprev = self.sig
        fscale = None
        converged = False
        q = sig_new = None
        f_int = None
        for it in range(max_iter):
            q, sig_new, C3 = self.compute_state(d_try, qprev, sigprev, True)
            f_int, K = self.assemble(sig_new, C3)
            r = f_int[self.free]
            rnorm = np.linalg.norm(r)
            if fscale is None:
                fscale = max(np.linalg.norm(f_int[self.load_dofs]), 1.0)
            rel = rnorm / max(fscale, 1e-12)
            if rel < tol:
                converged = True
                break
            Kff = K[self.free][:, self.free]
            try:
                dd = spla.spsolve(Kff, -r)
            except Exception as e:
                print('spsolve failed', e)
                return False, None
            if not np.all(np.isfinite(dd)):
                print('nonfinite solve')
                return False, None
            # backtracking line search on residual norm
            lam = 1.0
            accepted = False
            for ls in range(10):
                d_cand = d_try.copy()
                d_cand[self.free] += lam * dd
                q_c, sig_c, _ = self.compute_state(d_cand, qprev, sigprev, False)
                f_c, _ = self.assemble(sig_c, None)
                r_c = f_c[self.free]
                rn_c = np.linalg.norm(r_c)
                if verbose:
                    print(f'    it {it:2d} ls {ls} lam={lam:.3g} r={rnorm:.3e} -> {rn_c:.3e}')
                if rn_c < (1.0 - 1e-4 * lam) * rnorm or rn_c / max(fscale, 1e-12) < tol:
                    d_try = d_cand
                    accepted = True
                    break
                lam *= 0.5
            if not accepted:
                # accept small damped step
                if verbose:
                    print('    line search failed; accepting 0.5 step')
                d_cand = d_try.copy()
                d_cand[self.free] += 0.05 * dd
                d_try = d_cand
            dnorm = np.linalg.norm(lam * dd)
            if verbose:
                print(f'    it {it:2d} r={rnorm:.3e} rel={rel:.2e} dd={dnorm:.3e}')
        if not converged:
            q, sig_new, C3 = self.compute_state(d_try, qprev, sigprev, False)
            f_int, _ = self.assemble(sig_new, None)
            r = f_int[self.free]
            rel = np.linalg.norm(r) / max(fscale if fscale else 1.0, 1.0)
            if verbose:
                print('    final rel', rel)
            if rel < tol * 5:
                converged = True
            else:
                return False, None

        # accept
        self.d = d_try
        self.qprev = q
        self.sig = sig_new
        if f_int is None:
            f_int, _ = self.assemble(sig_new, None)
        R = f_int[self.load_dofs].sum()
        q_bearing = -R  # half-width = 1 m, so average pressure = half load / 1 m
        return True, float(q_bearing)


def run_case(args):
    t0 = time.time()
    model = FootingModel(args.Lx, args.Ly, args.nx1, args.nx2, args.ny,
                         args.rx1, args.rx2, args.ry, reg_alpha=args.reg_alpha)
    print(f'mesh: Ne={model.Ne} Nn={model.Nn} ndof={model.ndof} free={model.free.size} '
          f'footing_nodes={len(model.footing_nodes)}')
    deltas = []
    d = args.d0
    if args.dmax <= 0:
        raise ValueError
    # build step schedule: smaller early then larger
    while d <= args.dmax + 1e-12:
        deltas.append(d)
        # increment growth
        if d < 0.01:
            inc = args.d0
        else:
            inc = args.dinc
        d += inc
    results = []
    tstart = time.time()
    for k, delta in enumerate(deltas):
        ok, qb = model.solve_step(delta, max_iter=args.max_iter, tol=args.tol,
                                  verbose=args.verbose)
        if not ok:
            print(f'FAILED to converge at step {k} delta={delta:.5f}')
            break
        results.append((delta, qb))
        print(f'step {k:3d} delta={delta:.5f} q={qb:.4f} kPa  '
              f'elapsed={time.time()-tstart:.1f}s', flush=True)
    # save
    if args.out:
        os.makedirs(os.path.dirname(args.out), exist_ok=True)
        np.savez(args.out, deltas=np.array([r[0] for r in results]),
                 q=np.array([r[1] for r in results]),
                 X=model.X, Y=model.Y, conn=model.conn,
                 sig=model.sig.reshape(model.Ne, 4, 4),
                 d=model.d, qprev=model.qprev)
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--Lx', type=float, default=12.0)
    ap.add_argument('--Ly', type=float, default=12.0)
    ap.add_argument('--nx1', type=int, default=16)
    ap.add_argument('--nx2', type=int, default=40)
    ap.add_argument('--ny', type=int, default=48)
    ap.add_argument('--rx1', type=float, default=0.93)
    ap.add_argument('--rx2', type=float, default=1.06)
    ap.add_argument('--ry', type=float, default=1.06)
    ap.add_argument('--d0', type=float, default=0.002)
    ap.add_argument('--dinc', type=float, default=0.002)
    ap.add_argument('--dmax', type=float, default=0.1)
    ap.add_argument('--max_iter', type=int, default=25)
    ap.add_argument('--tol', type=float, default=1e-6)
    ap.add_argument('--verbose', action='store_true')
    ap.add_argument('--out', type=str, default='')
    ap.add_argument('--reg_alpha', type=float, default=0.0)
    args = ap.parse_args()
    res = run_case(args)
    if res:
        print('last:', res[-1])


if __name__ == '__main__':
    main()
