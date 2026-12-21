#!/usr/bin/env python3
"""Plane-strain elasto-plastic FE slope stability analysis (SSRM).

Quadrilateral 9-node (Q2 Lagrange) isoparametric elements on a structured
mesh fitted to the slope geometry.  Mohr-Coulomb perfect plasticity,
non-associated (psi = 0), gravity loaded first elastically.
"""
import time
import json
import sys
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

# ----------------------- problem parameters ------------------------------
H = 10.0                 # slope height (m)
RUN = 20.0               # horizontal slope run = 2*H (2H:1V)
c0 = 10.0                # kPa
phi0 = np.deg2rad(20.0)  # rad
gamma = 20.0             # kN/m3
E = 1.0e5                # kPa
nu = 0.3
psi = 0.0


# ----------------------- mesh / shape functions --------------------------
def make_mesh(nx, ny, Lb=40.0):
    W = RUN + Lb
    ns = 2 * nx + 1
    nt = 2 * ny + 1
    s = np.linspace(0.0, 1.0, ns)
    t = np.linspace(0.0, 1.0, nt)
    S, T = np.meshgrid(s, t)          # shape (nt, ns)
    X = S * W + RUN * T * (1.0 - S)
    Y = T * H
    coords = np.stack([X.ravel(), Y.ravel()], axis=1)

    ex = np.repeat(np.arange(nx), ny)
    ey = np.tile(np.arange(ny), nx)
    nelem = nx * ny
    elem_nodes = np.zeros((nelem, 9), dtype=int)
    for b in range(3):
        for a in range(3):
            ii = 2 * ex + a
            jj = 2 * ey + b
            elem_nodes[:, b * 3 + a] = jj * ns + ii
    return coords, elem_nodes, ns, nt, nx, ny, W


def shape_q2():
    # 1D quadratic Lagrange on [-1,1], nodes -1,0,1
    gp = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)])
    gw = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
    pts = []
    wts = []
    for b in range(3):
        for a in range(3):
            pts.append((gp[a], gp[b]))
            wts.append(gw[a] * gw[b])
    pts = np.array(pts)   # (ngp,2)
    wts = np.array(wts)   # (ngp,)
    ngp = 9
    N = np.zeros((ngp, 9))
    dNdxi = np.zeros((ngp, 9))
    dNdeta = np.zeros((ngp, 9))
    for q, (xi, eta) in enumerate(pts):
        Lxi = np.array([0.5 * xi * (xi - 1.0), 1.0 - xi * xi, 0.5 * xi * (xi + 1.0)])
        dLxi = np.array([xi - 0.5, -2.0 * xi, xi + 0.5])
        Leta = np.array([0.5 * eta * (eta - 1.0), 1.0 - eta * eta, 0.5 * eta * (eta + 1.0)])
        dLeta = np.array([eta - 0.5, -2.0 * eta, eta + 0.5])
        for b in range(3):
            for a in range(3):
                n = b * 3 + a
                N[q, n] = Lxi[a] * Leta[b]
                dNdxi[q, n] = dLxi[a] * Leta[b]
                dNdeta[q, n] = Lxi[a] * dLeta[b]
    return N, dNdxi, dNdeta, wts


class FEModel:
    def __init__(self, nx, ny, Lb=40.0, mc3d=False):
        self.mc3d = mc3d
        self.coords, self.elem_nodes, self.ns, self.nt, self.nx, self.ny, self.W = make_mesh(nx, ny, Lb)
        self.nelem = nx * ny
        self.nnode = self.coords.shape[0]
        self.ndof = 2 * self.nnode
        self.ngp = 9
        N_qn, dxi_qn, deta_qn, wgp = shape_q2()
        self.N = N_qn       # (ngp, node)
        self.wgp = wgp

        X = self.coords[self.elem_nodes, 0]   # (nelem,9)
        Y = self.coords[self.elem_nodes, 1]
        x_xi = np.einsum('qn,en->eq', dxi_qn, X)
        y_xi = np.einsum('qn,en->eq', dxi_qn, Y)
        x_eta = np.einsum('qn,en->eq', deta_qn, X)
        y_eta = np.einsum('qn,en->eq', deta_qn, Y)
        detJ = x_xi * y_eta - y_xi * x_eta
        self.detJ = detJ
        if np.min(detJ) <= 0:
            raise RuntimeError('Non-positive Jacobian: %g' % np.min(detJ))
        dNdx = (y_eta[:, :, None] * dxi_qn[None, :, :] - y_xi[:, :, None] * deta_qn[None, :, :]) / detJ[:, :, None]
        dNdy = (-x_eta[:, :, None] * dxi_qn[None, :, :] + x_xi[:, :, None] * deta_qn[None, :, :]) / detJ[:, :, None]
        self.dNdx = dNdx       # (nelem,ngp,9)
        self.dNdy = dNdy
        self.weight = wgp[None, :] * detJ   # (nelem,ngp)
        # B matrix (nelem,ngp,3,18)
        B = np.zeros((self.nelem, self.ngp, 3, 18))
        for n in range(9):
            B[:, :, 0, 2 * n] = dNdx[:, :, n]
            B[:, :, 1, 2 * n + 1] = dNdy[:, :, n]
            B[:, :, 2, 2 * n] = dNdy[:, :, n]
            B[:, :, 2, 2 * n + 1] = dNdx[:, :, n]
        self.B = B
        self.elem_dofs = (2 * self.elem_nodes[:, :, None] + np.array([0, 1])[None, None, :]).reshape(self.nelem, 18)

        # boundary conditions
        fixed = np.zeros(self.ndof, dtype=bool)
        # bottom row (t=0): j=0 -> nodes 0..ns-1, both components fixed
        bottom_nodes = np.arange(self.ns)
        fixed[2 * bottom_nodes] = True
        fixed[2 * bottom_nodes + 1] = True
        # right column (s=1): i=ns-1, j=0..nt-1, ux fixed only
        jj = np.arange(self.nt)
        right_nodes = jj * self.ns + (self.ns - 1)
        fixed[2 * right_nodes] = True
        self.fixed = fixed
        self.free = ~fixed

        # elastic constants
        self.lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
        self.G = E / (2.0 * (1.0 + nu))
        lam, G = self.lam, self.G
        self.D = np.array([[lam + 2 * G, lam, 0.0],
                           [lam, lam + 2 * G, 0.0],
                           [0.0, 0.0, G]])
        # consistent body force vector (gravity in -y)
        Nint = np.einsum('eq,eqn->en', self.weight, np.broadcast_to(N_qn[None, :, :], (self.nelem, self.ngp, 9)))
        fext = np.zeros(self.ndof)
        y_dofs = self.elem_dofs[:, 1::2].ravel()
        vals = (-gamma * Nint).ravel()
        np.add.at(fext, y_dofs, vals)
        self.fext = fext
        self.fref = np.linalg.norm(fext[self.free])

    # ---------------- strain ------------------------------------------------
    def strain(self, u):
        ue = u[self.elem_dofs].reshape(self.nelem, 9, 2)  # (nelem,9,2)
        # flatten node-major matches B column ordering
        uf = ue.reshape(self.nelem, 18)
        eps = np.einsum('eqij,ej->eqi', self.B, uf)   # (nelem,ngp,3)
        return eps

    # ---------------- Mohr-Coulomb return mapping ---------------------------
    def return_map(self, sig, deps, c, phi, tol_yield=1e-9):
        """sig: (N,4) committed [sxx,syy,szz,sxy]; deps: (N,3) [exx,eyy,gxy].
        Returns new stress (N,4) and updated flag maybe.
        Tension positive convention."""
        lam, G = self.lam, self.G
        exx = deps[:, 0]
        eyy = deps[:, 1]
        gxy = deps[:, 2]
        sxx = sig[:, 0] + (lam + 2 * G) * exx + lam * eyy
        syy = sig[:, 1] + lam * exx + (lam + 2 * G) * eyy
        szz = sig[:, 2] + lam * (exx + eyy)
        sxy = sig[:, 3] + G * gxy

        out = np.empty_like(sig)
        if not self.mc3d:
            # 2D plane-strain Mohr-Coulomb (yield on in-plane principal stresses;
            # out-of-plane stress remains elastic and does not enter yield)
            mean = 0.5 * (sxx + syy)
            diff = 0.5 * (sxx - syy)
            R = np.hypot(diff, sxy)
            pA = mean + R      # major in-plane principal stress (max tensile)
            pB = mean - R      # minor in-plane principal stress
            theta = 0.5 * np.arctan2(2.0 * sxy, sxx - syy)
            ct = np.cos(theta)
            st = np.sin(theta)
            sinphi = np.sin(phi)
            cosphi = np.cos(phi)
            kk = 2.0 * c * cosphi
            h = (1.0 + sinphi) * pA - (1.0 - sinphi) * pB - kk
            yielded = h > tol_yield
            sapex = c * cosphi / sinphi
            dsA = np.zeros_like(pA)
            dsB = np.zeros_like(pA)
            q = 0.5 * h
            ok = pA - q >= pB + q
            dsA[yielded & ok] = -q[yielded & ok]
            dsB[yielded & ok] = q[yielded & ok]
            bad = yielded & (~ok)
            dsA[bad] = sapex - pA[bad]
            dsB[bad] = sapex - pB[bad]
            dsxx = dsA * ct * ct + dsB * st * st
            dsyy = dsA * st * st + dsB * ct * ct
            dsxy = (dsA - dsB) * ct * st
            out[:, 0] = sxx + dsxx
            out[:, 1] = syy + dsyy
            out[:, 2] = szz
            out[:, 3] = sxy + dsxy
            return out

        N = sig.shape[0]
        mean = 0.5 * (sxx + syy)
        diff = 0.5 * (sxx - syy)
        R = np.hypot(diff, sxy)
        pA = mean + R
        pB = mean - R
        theta = 0.5 * np.arctan2(2.0 * sxy, sxx - syy)
        ct = np.cos(theta)
        st = np.sin(theta)

        vals = np.stack([pA, pB, szz], axis=1)  # (N,3)
        vx = np.stack([ct, -st, np.zeros(N)], axis=1)
        vy = np.stack([st, ct, np.zeros(N)], axis=1)
        vz = np.stack([np.zeros(N), np.zeros(N), np.ones(N)], axis=1)
        order = np.argsort(-vals, axis=1)
        vals_s = np.take_along_axis(vals, order, axis=1)
        vx_s = np.take_along_axis(vx, order, axis=1)
        vy_s = np.take_along_axis(vy, order, axis=1)
        vz_s = np.take_along_axis(vz, order, axis=1)
        s1 = vals_s[:, 0]
        s2 = vals_s[:, 1]
        s3 = vals_s[:, 2]
        sinphi = np.sin(phi)
        cosphi = np.cos(phi)
        k = 2.0 * c * cosphi
        M = s1 + s2 + s3

        # Smooth face (active pair s1-s3)
        h13 = (1.0 + sinphi) * s1 - (1.0 - sinphi) * s3 - k
        q = 0.5 * h13
        n1 = s1 - q
        n2 = s2.copy()
        n3 = s3 + q
        yielded = h13 > tol_yield
        out_s = vals_s.copy()
        ok_smooth = (~yielded) | ((n1 >= n2 - 1e-8) & (n3 <= n2 + 1e-8))
        # smooth return
        out_s[ok_smooth & yielded, 0] = n1[ok_smooth & yielded]
        out_s[ok_smooth & yielded, 2] = n3[ok_smooth & yielded]
        # points remaining need edge or apex return
        rem = ~ok_smooth
        sapex = c * cosphi / sinphi  # tensile hydrostatic apex
        M_apex = 3.0 * sapex
        apex = rem & (M >= M_apex - 1e-8)
        out_s[apex, :] = sapex
        # Edge with two equal maximum stresses (active pairs 1-3 and 2-3)
        edgeA = rem & (~apex) & (n1 < n2)
        if np.any(edgeA):
            m = ((1.0 - sinphi) * M + k) / (3.0 - sinphi)
            s3e = M - 2.0 * m
            validA = edgeA & (m <= s2 + 1e-7) & (s3e <= m + 1e-7)
            out_s[validA, 0] = m[validA]
            out_s[validA, 1] = m[validA]
            out_s[validA, 2] = s3e[validA]
            # if invalid fallback apex-like
            badA = edgeA & (~validA)
            out_s[badA, :] = sapex
        # Edge with two equal minimum stresses (active pairs 1-2 and 1-3)
        edgeB = rem & (~apex) & (~edgeA) & (n3 > n2)
        if np.any(edgeB):
            m = ((1.0 + sinphi) * M - k) / (3.0 + sinphi)
            s1e = M - 2.0 * m
            validB = edgeB & (m >= s2 - 1e-7) & (s1e >= m - 1e-7)
            out_s[validB, 0] = s1e[validB]
            out_s[validB, 1] = m[validB]
            out_s[validB, 2] = m[validB]
            badB = edgeB & (~validB)
            out_s[badB, :] = sapex
        # any other remaining point (e.g. smooth invalid but neither edge condition)
        other = rem & (~apex) & (~edgeA) & (~edgeB)
        if np.any(other):
            out_s[other, :] = sapex
        ds = out_s - vals_s
        dsxx = np.sum(ds * vx_s * vx_s, axis=1)
        dsyy = np.sum(ds * vy_s * vy_s, axis=1)
        dszz = np.sum(ds * vz_s * vz_s, axis=1)
        dsxy = np.sum(ds * vx_s * vy_s, axis=1)
        out = np.empty_like(sig)
        out[:, 0] = sxx + dsxx
        out[:, 1] = syy + dsyy
        out[:, 2] = szz + dszz
        out[:, 3] = sxy + dsxy
        return out

    def stress_and_tangent(self, sig_comm, deps, c, phi):
        """Return (stress(N,4), C(N,3,3)) with consistent tangent for in-plane
        stress components [xx,yy,xy] w.r.t strain [xx,yy,gxy]."""
        base = self.return_map(sig_comm, deps, c, phi)
        N = deps.shape[0]
        if False and not self.mc3d:
            # analytic consistent tangent for 2D smooth MC active face
            lam, G = self.lam, self.G
            exx, eyy, gxy = deps[:, 0], deps[:, 1], deps[:, 2]
            sxx = sig_comm[:, 0] + (lam + 2 * G) * exx + lam * eyy
            syy = sig_comm[:, 1] + lam * exx + (lam + 2 * G) * eyy
            sxy = sig_comm[:, 3] + G * gxy
            mean = 0.5 * (sxx + syy)
            diff = 0.5 * (sxx - syy)
            R = np.hypot(diff, sxy)
            pA = mean + R
            pB = mean - R
            theta = 0.5 * np.arctan2(2.0 * sxy, sxx - syy)
            ct = np.cos(theta)
            st = np.sin(theta)
            sinphi = np.sin(phi)
            cosphi = np.cos(phi)
            kk = 2.0 * c * cosphi
            h = (1.0 + sinphi) * pA - (1.0 - sinphi) * pB - kk
            q = 0.5 * h
            plastic = (h > 1e-9) & (pA - q >= pB + q)
            QA = np.stack([ct * ct, st * st, 2.0 * ct * st], axis=1)
            QB = np.stack([st * st, ct * ct, -2.0 * ct * st], axis=1)
            mf = (1.0 + sinphi) * QA - (1.0 - sinphi) * QB
            pv = QA - QB
            D = self.D
            Dp = pv @ D.T
            mD = mf @ D
            denom = np.sum(mf * Dp, axis=1)
            C = np.tile(D, (N, 1, 1))
            if np.any(plastic):
                corr = (Dp[plastic, :, None] * mD[plastic, None, :]) / denom[plastic, None, None]
                C[plastic] = D[None, :, :] - corr
            return base, C
        C = np.empty((N, 3, 3))
        delta = 1e-7
        for j in range(3):
            dp = deps.copy()
            dp[:, j] += delta
            sp = self.return_map(sig_comm, dp, c, phi)
            C[:, 0, j] = (sp[:, 0] - base[:, 0]) / delta
            C[:, 1, j] = (sp[:, 1] - base[:, 1]) / delta
            C[:, 2, j] = (sp[:, 3] - base[:, 3]) / delta
        return base, C

    # ---------------- assembly ----------------------------------------------
    def internal_force(self, stress4):
        sxx = stress4[:, 0].reshape(self.nelem, self.ngp)
        syy = stress4[:, 1].reshape(self.nelem, self.ngp)
        sxy = stress4[:, 3].reshape(self.nelem, self.ngp)
        fx = np.einsum('eq,eqn,eq->en', self.weight, self.dNdx, sxx) + \
             np.einsum('eq,eqn,eq->en', self.weight, self.dNdy, sxy)
        fy = np.einsum('eq,eqn,eq->en', self.weight, self.dNdy, syy) + \
             np.einsum('eq,eqn,eq->en', self.weight, self.dNdx, sxy)
        fe = np.empty((self.nelem, 18))
        fe[:, 0::2] = fx
        fe[:, 1::2] = fy
        fint = np.zeros(self.ndof)
        np.add.at(fint, self.elem_dofs.ravel(), fe.ravel())
        return fint

    def assemble_tangent(self, C):
        C = C.reshape(self.nelem, self.ngp, 3, 3)
        Ke = np.zeros((self.nelem, 18, 18))
        for q in range(self.ngp):
            Bq = self.B[:, q, :, :]          # (nelem,3,18)
            Cq = C[:, q, :, :]               # (nelem,3,3)
            wq = self.weight[:, q]
            tmp = np.einsum('eab,ebj->eaj', Cq, Bq)
            Ke += np.einsum('e,eai,eaj->eij', wq, Bq, tmp)
        ed = self.elem_dofs
        I = np.broadcast_to(ed[:, :, None], (self.nelem, 18, 18)).ravel()
        J = np.broadcast_to(ed[:, None, :], (self.nelem, 18, 18)).ravel()
        K = sparse.coo_matrix((Ke.ravel(), (I, J)), shape=(self.ndof, self.ndof)).tocsr()
        return K

    # ---------------- elastic gravity stage ---------------------------------
    def gravity_stage(self):
        C0 = np.tile(self.D, (self.nelem * self.ngp, 1, 1))
        K = self.assemble_tangent(C0)
        u = np.zeros(self.ndof)
        Kff = K[self.free][:, self.free]
        rhs = self.fext[self.free]
        u[self.free] = spsolve(Kff, rhs)
        eps = self.strain(u)
        epsf = eps.reshape(-1, 3)
        lam, G = self.lam, self.G
        sig = np.empty((epsf.shape[0], 4))
        sig[:, 0] = (lam + 2 * G) * epsf[:, 0] + lam * epsf[:, 1]
        sig[:, 1] = lam * epsf[:, 0] + (lam + 2 * G) * epsf[:, 1]
        sig[:, 2] = lam * (epsf[:, 0] + epsf[:, 1])
        sig[:, 3] = G * epsf[:, 2]
        return u, eps, eps, sig.reshape(self.nelem, self.ngp, 4)

    # ---------------- nonlinear equilibrium step ----------------------------
    def solve_step(self, u0, eps_comm, sig_comm, c, phi, maxit=60, tol=1e-5, verbose=False, du_cap=None):
        u = u0.copy()
        sig_cf = sig_comm.reshape(-1, 4)
        eps_cf = eps_comm.reshape(-1, 3)
        epstol = tol * self.fref
        sig_last = None
        eps_last = None
        rn_hist = []
        it = 0
        for it in range(1, maxit + 1):
            eps = self.strain(u)
            deps = (eps - eps_comm).reshape(-1, 3)
            stress, C = self.stress_and_tangent(sig_cf, deps, c, phi)
            fint = self.internal_force(stress)
            R = fint - self.fext
            rn = np.linalg.norm(R[self.free])
            if verbose:
                print(f'    it {it:2d}  |R|/fref = {rn / self.fref:.3e}', flush=True)
            if rn <= epstol:
                sig_last = stress
                eps_last = eps
                return True, u, eps, stress.reshape(self.nelem, self.ngp, 4), it, rn / self.fref
            rn_hist.append(rn)
            ref = max(rn_hist[-8:])
            K = self.assemble_tangent(C)
            Kff = K[self.free][:, self.free]
            try:
                du_f = spsolve(Kff, -R[self.free])
            except Exception as ex:
                if verbose:
                    print('    solve failed:', ex)
                return False, u, eps, stress.reshape(self.nelem, self.ngp, 4), it, rn / self.fref
            if not np.all(np.isfinite(du_f)):
                return False, u, eps, stress.reshape(self.nelem, self.ngp, 4), it, rn / self.fref
            du = np.zeros(self.ndof)
            du[self.free] = du_f
            if du_cap is not None:
                dumax = np.abs(du).max()
                if dumax > du_cap:
                    du *= du_cap / dumax
            # Non-monotone line search: elastoplastic active-set changes can
            # make the residual rise temporarily during a full Newton step.
            alpha = 1.0
            accepted = False
            best = None
            for ls in range(14):
                ut = u + alpha * du
                epst = self.strain(ut)
                depst = (epst - eps_comm).reshape(-1, 3)
                st = self.return_map(sig_cf, depst, c, phi)
                Rt = self.internal_force(st) - self.fext
                rtn = np.linalg.norm(Rt[self.free])
                if not np.isfinite(rtn):
                    alpha *= 0.5
                    continue
                if best is None or rtn < best[0]:
                    best = (rtn, alpha, ut, epst, st)
                if rtn <= epstol:
                    u = ut
                    accepted = True
                    break
                if ls == 0 and rtn <= max(100.0 * rn, 100.0 * ref):
                    u = ut
                    accepted = True
                    break
                if rtn < ref:
                    u = ut
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                rtn, alpha, ut, epst, st = best
                if verbose:
                    print(f'    line search used best alpha={alpha:g} rn={rtn/self.fref:.3e}')
                if not np.isfinite(rtn) or rtn > max(50.0 * ref, 10.0 * rn):
                    return False, u, self.strain(u), st.reshape(self.nelem, self.ngp, 4), it, rtn / self.fref
                u = ut
            if np.abs(u).max() > 1e6:
                return False, u, self.strain(u), stress.reshape(self.nelem, self.ngp, 4), it, rn / self.fref
        # not converged
        eps = self.strain(u)
        deps = (eps - eps_comm).reshape(-1, 3)
        stress = self.return_map(sig_cf, deps, c, phi)
        return False, u, eps, stress.reshape(self.nelem, self.ngp, 4), maxit, rn / self.fref


def run_ssrm(nx=40, ny=20, Lb=40.0, F_start=1.0, F_end=1.6, dF=0.02,
             tol=1e-5, maxit=50, verbose=True, u_stop=0.5, mc3d=False,
             dF_min=2e-4, dF_max=None, max_small_fail=12, du_cap=None,
             load_state=None, save_state=None):
    t0 = time.time()
    model = FEModel(nx, ny, Lb=Lb, mc3d=mc3d)
    if verbose:
        print(f'Mesh: nx={nx} ny={ny} elems={model.nelem} nodes={model.nnode} dofs={model.ndof} Lb={Lb} mc3d={mc3d}', flush=True)
    if load_state is not None:
        dat = np.load(load_state)
        u = dat['u'].copy()
        eps_comm = dat['eps_comm'].copy()
        sig_comm = dat['sig_comm'].copy()
        F_start = float(dat['F'])
        if verbose:
            print(f'Loaded state at F={F_start:.5f} from {load_state}', flush=True)
    else:
        u, eps, sig3, sig4 = model.gravity_stage()
        eps_comm = eps.copy()
        sig_comm = sig4.copy()
        if verbose:
            print(f'Gravity elastic done, max |u|={np.abs(u).max():.4e} m, time={time.time()-t0:.1f}s', flush=True)
    history = []
    last_good_F = F_start
    fail_F = None
    dF_cur = float(dF)
    dF_hi = float(dF if dF_max is None else dF_max)
    fail_count = 0
    F = F_start
    while F < F_end - 1e-12:
        F_try = min(F + dF_cur, F_end)
        cF = c0 / F_try
        phiF = np.arctan(np.tan(phi0) / F_try)
        if verbose:
            print(f'--- F = {F_try:.4f}  c={cF:.3f} phi={np.rad2deg(phiF):.3f}  dF={dF_cur:.4f} ---', flush=True)
        ok, u_new, eps_new, sig_new, it, rel = model.solve_step(
            u, eps_comm, sig_comm, cF, phiF, maxit=maxit, tol=tol, verbose=verbose, du_cap=du_cap)
        maxu = np.abs(u_new).max()
        du_max = np.abs(u_new - u).max()
        if verbose:
            print(f'    ok={ok} it={it} rel={rel:.2e} max|u|={maxu:.4e} max|du|={du_max:.4e} t={time.time()-t0:.1f}s', flush=True)
        good = ok and np.isfinite(maxu) and maxu <= u_stop and du_max <= u_stop
        if not good:
            fail_F = F_try
            fail_count += 1
            if verbose:
                print(f'    step failed; reducing dF (fail_count={fail_count})', flush=True)
            if dF_cur > dF_min and fail_count <= max_small_fail:
                dF_cur = max(dF_cur * 0.5, dF_min)
                continue
            else:
                if verbose:
                    print(f'*** Failure at F={F_try:.4f} (last good {last_good_F:.4f})', flush=True)
                break
        # accept
        u = u_new
        eps_comm = eps_new
        sig_comm = sig_new
        last_good_F = F_try
        F = F_try
        fail_count = 0
        history.append({'F': float(F), 'max_u': float(maxu), 'max_du': float(du_max),
                        'iter': int(it), 'rel': float(rel), 'dF': float(dF_cur)})
        # adapt step size
        if it <= 7:
            dF_cur = min(dF_hi, dF_cur * 1.4)
        elif it >= 20:
            dF_cur = max(dF_min, dF_cur * 0.7)
    if save_state is not None:
        np.savez(save_state, u=u, eps_comm=eps_comm, sig_comm=sig_comm,
                 F=last_good_F, nx=nx, ny=ny, Lb=Lb, mc3d=mc3d)
    result = {
        'nx': nx, 'ny': ny, 'Lb': Lb, 'mc3d': mc3d,
        'last_good_F': float(last_good_F),
        'fail_F': None if fail_F is None else float(fail_F),
        'history': history,
        'time': time.time() - t0,
    }
    if verbose:
        print(f'Done: last_good_F={last_good_F:.4f} fail_F={fail_F} time={time.time()-t0:.1f}s', flush=True)
    return model, result, (u, eps_comm, sig_comm)


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument('--nx', type=int, default=40)
    p.add_argument('--ny', type=int, default=20)
    p.add_argument('--Lb', type=float, default=40.0)
    p.add_argument('--Fstart', type=float, default=1.0)
    p.add_argument('--Fend', type=float, default=1.6)
    p.add_argument('--dF', type=float, default=0.02)
    p.add_argument('--tol', type=float, default=1e-5)
    p.add_argument('--maxit', type=int, default=50)
    p.add_argument('--ustop', type=float, default=0.5)
    p.add_argument('--mc3d', action='store_true')
    p.add_argument('--dFmin', type=float, default=2e-4)
    p.add_argument('--dFmax', type=float, default=None)
    p.add_argument('--ducap', type=float, default=None)
    p.add_argument('--loadstate', type=str, default=None)
    p.add_argument('--savestate', type=str, default=None)
    p.add_argument('--out', type=str, default='')
    args = p.parse_args()
    model, res, state = run_ssrm(nx=args.nx, ny=args.ny, Lb=args.Lb,
                                 F_start=args.Fstart, F_end=args.Fend, dF=args.dF,
                                 tol=args.tol, maxit=args.maxit, u_stop=args.ustop,
                                 verbose=True, mc3d=args.mc3d,
                                 dF_min=args.dFmin, dF_max=args.dFmax,
                                 du_cap=args.ducap, load_state=args.loadstate,
                                 save_state=args.savestate)
    if args.out:
        with open(args.out, 'w') as fh:
            json.dump(res, fh, indent=2)
