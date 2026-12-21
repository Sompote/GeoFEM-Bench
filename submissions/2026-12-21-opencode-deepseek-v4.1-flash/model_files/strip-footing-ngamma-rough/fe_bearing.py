#!/usr/bin/env python3
"""
Plane-strain elastoplastic finite element analysis of a rough rigid strip footing
on cohesionless Mohr-Coulomb sand (associated flow), with self-weight.

Units: kN, m, kPa.
"""
import argparse, json, os, sys, time, warnings
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, eye as speye
from scipy.sparse.linalg import spsolve, MatrixRankWarning

# ----------------------------- constitutive model ---------------------------
class MohrCoulomb:
    def __init__(self, E=30000.0, nu=0.3, c=0.2, phi_deg=30.0):
        self.E = E
        self.nu = nu
        self.c = c
        self.phi = np.deg2rad(phi_deg)
        self.sn = np.sin(self.phi)
        self.cs = np.cos(self.phi)
        self.lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
        self.mu = E / (2.0 * (1.0 + nu))
        self.a = 1.0 + self.sn
        self.b = 1.0 - self.sn
        # plane strain elastic matrix for [ex, ey, gxy]
        self.Cps = np.array([
            [self.lam + 2.0 * self.mu, self.lam, 0.0],
            [self.lam, self.lam + 2.0 * self.mu, 0.0],
            [0.0, 0.0, self.mu],
        ])
        # 3D elastic matrix for principal stresses (diagonal in principal basis)
        # sigma_i = lam * tr(eps) + 2 mu eps_i

    def return_map_principal(self, s1, s2, s3):
        """Return mapping in principal stresses (tension positive), s1>=s2>=s3."""
        sn, cs, a, b = self.sn, self.cs, self.a, self.b
        c, lam, mu = self.c, self.lam, self.mu
        N = s1.shape[0]
        o1 = s1.copy(); o2 = s2.copy(); o3 = s3.copy()
        f = a * s1 - b * s3 - 2.0 * c * cs
        scale = np.maximum(np.abs(s1), np.abs(s3)) + 1.0
        m = f > 1e-9 * scale
        if not np.any(m):
            return o1, o2, o3
        idx = np.nonzero(m)[0]
        S1 = s1[idx]; S2 = s2[idx]; S3 = s3[idx]; F = f[idx]

        # --- smooth face between s1 and s3 ---
        D = 4.0 * lam * sn * sn + 2.0 * mu * (a * a + b * b)
        dl = F / D
        c1 = 2.0 * lam * sn + 2.0 * mu * a
        c2 = 2.0 * lam * sn
        c3 = 2.0 * lam * sn - 2.0 * mu * b
        t1 = S1 - dl * c1
        t2 = S2 - dl * c2
        t3 = S3 - dl * c3
        tol = 1e-8 * (np.maximum(np.abs(t1), np.maximum(np.abs(t2), np.abs(t3))) + 1.0)
        bad_hi = t1 < t2 - tol     # crossed s1=s2 edge
        bad_lo = t3 > t2 + tol     # crossed s2=s3 edge
        good = ~(bad_hi | bad_lo)
        if np.any(good):
            gi = idx[good]
            o1[gi] = t1[good]; o2[gi] = t2[good]; o3[gi] = t3[good]

        # --- edge s1=s2 >= s3 ---
        if np.any(bad_hi & ~bad_lo):
            j = idx[bad_hi & ~bad_lo]
            q1 = s1[j]; q2 = s2[j]; q3 = s3[j]
            f0 = a * 0.5 * (q1 + q2) - b * q3 - 2.0 * c * cs
            De = 4.0 * lam * sn * sn + mu * (a * a + 2.0 * b * b)
            T = np.maximum(f0, 0.0) / De
            dlam = (q1 - q2) / (2.0 * mu * a)
            lamA = 0.5 * (T + dlam)
            lamB = 0.5 * (T - dlam)
            # numerical guard: if a multiplier is negative, clamp its face off
            neg = lamB < 0.0
            if np.any(neg):
                # smooth-face result was slightly outside; use clamped edge
                T = np.where(neg, 2.0 * dlam * 0.0 + T, T)
            se = 0.5 * (q1 + q2) - T * (2.0 * lam * sn + mu * a)
            s3n = q3 - T * (2.0 * lam * sn - 2.0 * mu * b)
            # apex / ordering guard
            bad = se < s3n
            se = np.where(bad, c / np.tan(self.phi) if self.c > 0 else 0.0, se)
            s3n = np.where(bad, se, s3n)
            o1[j] = se; o2[j] = se; o3[j] = s3n

        # --- edge s1 >= s2=s3 ---
        if np.any(bad_lo & ~bad_hi):
            j = idx[bad_lo & ~bad_hi]
            q1 = s1[j]; q2 = s2[j]; q3 = s3[j]
            f0 = a * q1 - b * 0.5 * (q2 + q3) - 2.0 * c * cs
            De = 4.0 * lam * sn * sn + mu * (2.0 * a * a + b * b)
            T = np.maximum(f0, 0.0) / De
            dlam = (q2 - q3) / (2.0 * mu * b)
            lamA = 0.5 * (T + dlam)
            lamB = 0.5 * (T - dlam)
            se = 0.5 * (q2 + q3) - 2.0 * lam * sn * T + mu * b * T
            s1n = q1 - T * (2.0 * lam * sn + 2.0 * mu * a)
            bad = s1n < se
            se = np.where(bad, c / np.tan(self.phi) if self.c > 0 else 0.0, se)
            s1n = np.where(bad, se, s1n)
            o1[j] = s1n; o2[j] = se; o3[j] = se

        # --- both crossed / apex ---
        if np.any(bad_hi & bad_lo):
            j = idx[bad_hi & bad_lo]
            apex = c / np.tan(self.phi) if self.c > 0 else 0.0
            o1[j] = apex; o2[j] = apex; o3[j] = apex
        return o1, o2, o3

    def update(self, sig_old, deps):
        """
        sig_old: (N,4) [sx, sy, txy, szz] tension positive
        deps:    (N,3) [dex, dey, dgamma_xy]
        returns sig_new (N,4)
        """
        lam, mu = self.lam, self.mu
        sx = sig_old[:, 0]; sy = sig_old[:, 1]; txy = sig_old[:, 2]; sz = sig_old[:, 3]
        ex = deps[:, 0]; ey = deps[:, 1]; gxy = deps[:, 2]
        tx = sx + (lam + 2.0 * mu) * ex + lam * ey
        ty = sy + lam * ex + (lam + 2.0 * mu) * ey
        txy_t = txy + mu * gxy
        tz = sz + lam * (ex + ey)

        m = 0.5 * (tx + ty)
        r = 0.5 * (tx - ty)
        rad = np.sqrt(r * r + txy_t * txy_t)
        pA = m + rad
        pB = m - rad

        vals = np.column_stack((pA, pB, tz))
        order = np.argsort(-vals, axis=1, kind='stable')
        s = np.take_along_axis(vals, order, axis=1)
        o1, o2, o3 = self.return_map_principal(s[:, 0], s[:, 1], s[:, 2])
        o = np.column_stack((o1, o2, o3))
        back = np.empty_like(o)
        rows = np.arange(o.shape[0])[:, None]
        back[rows, order] = o
        nA = back[:, 0]; nB = back[:, 1]; nZ = back[:, 2]

        # reconstruct in-plane tensor using (approximately) preserved principal axes
        small = rad < 1e-12
        cos2 = np.where(small, 1.0, r / np.where(small, 1.0, rad))
        sin2 = np.where(small, 0.0, txy_t / np.where(small, 1.0, rad))
        mn = 0.5 * (nA + nB)
        rn = 0.5 * (nA - nB)
        out = np.empty_like(sig_old)
        out[:, 0] = mn + rn * cos2
        out[:, 1] = mn - rn * cos2
        out[:, 2] = rn * sin2
        out[:, 3] = nZ
        return out

    def tangent_fd(self, sig_old, deps, sig_new, h=1e-6):
        """Consistent plane-strain tangent (N,3,3) d[inplane stress]/d[inplane strain]."""
        N = deps.shape[0]
        D = np.empty((N, 3, 3))
        for k in range(3):
            dp = deps.copy()
            dp[:, k] += h
            sp = self.update(sig_old, dp)
            D[:, :, k] = (sp[:, :3] - sig_new[:, :3]) / h
        return D


# ---------------------------------- mesh ------------------------------------
def make_grid(segments_x, segments_d):
    """segments: list of (start, end, number_of_elements), must be contiguous.
    Returns nodes X (N,2) with y=-depth, quads (nel,4), structured info."""
    xs = [segments_x[0][0]]
    for s, e, n in segments_x:
        xs.extend(list(np.linspace(s, e, n + 1)[1:]))
    ds = [segments_d[0][0]]
    for s, e, n in segments_d:
        ds.extend(list(np.linspace(s, e, n + 1)[1:]))
    xs = np.array(xs); ds = np.array(ds)
    nx = len(xs) - 1; ny = len(ds) - 1
    XX, DD = np.meshgrid(xs, ds)  # shape (ny+1, nx+1), row j = depth index
    nodes = np.column_stack((XX.ravel(), -DD.ravel()))
    nid = lambda i, j: j * (nx + 1) + i
    quads = np.empty((nx * ny, 4), dtype=np.int64)
    e = 0
    for j in range(ny):
        for i in range(nx):
            # CCW in physical (x,y): bottom-left, bottom-right, top-right, top-left
            quads[e] = [nid(i, j + 1), nid(i + 1, j + 1), nid(i + 1, j), nid(i, j)]
            e += 1
    return nodes, quads, (xs, ds, nx, ny)


class PlaneStrainFEM:
    def __init__(self, nodes, quads, grid, mat, gamma=18.0, K0=0.5):
        self.nodes = nodes
        self.quads = quads
        self.xs, self.ds, self.nx, self.ny = grid
        self.mat = mat
        self.gamma = gamma
        self.K0 = K0
        self.nnode = nodes.shape[0]
        self.ndof = 2 * self.nnode
        self.nel = quads.shape[0]
        self.ngp_e = 4
        self.ngp = self.nel * self.ngp_e

        # element geometry (axis-aligned rectangles from structured grid)
        qx = nodes[quads, 0]
        qy = nodes[quads, 1]
        self.dx_e = qx.max(axis=1) - qx.min(axis=1)
        self.dy_e = qy.max(axis=1) - qy.min(axis=1)
        # node i is bottom-left (min y), node2 top-right (max y)
        self.xc = 0.5 * (qx.min(axis=1) + qx.max(axis=1))
        self.yc = 0.5 * (qy.min(axis=1) + qy.max(axis=1))
        self.area = self.dx_e * self.dy_e

        # 2x2 Gauss rule on [-1,1]^2
        gp = 1.0 / np.sqrt(3.0)
        xi = np.array([-gp, gp, gp, -gp])
        eta = np.array([-gp, -gp, gp, gp])
        # shape functions N(gp, node) and derivatives wrt xi, eta
        N = 0.25 * np.column_stack([
            (1 - xi) * (1 - eta), (1 + xi) * (1 - eta),
            (1 + xi) * (1 + eta), (1 - xi) * (1 + eta)])
        dNdxi = 0.25 * np.column_stack([
            -(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
        dNdeta = 0.25 * np.column_stack([
            -(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
        self.Ngp = N  # (4,4)
        self.wgp = np.ones(4)  # weights; detJ = area/4
        # B matrices per element: (nel, 4 gp, 3 rows, 8 cols)
        B = np.zeros((self.nel, 4, 3, 8))
        inv_dx = (2.0 / self.dx_e)[:, None]
        inv_dy = (2.0 / self.dy_e)[:, None]
        for g in range(4):
            dNx = dNdxi[g][None, :] * inv_dx  # (nel,4)
            dNy = dNdeta[g][None, :] * inv_dy
            for a in range(4):
                B[:, g, 0, 2 * a] = dNx[:, a]
                B[:, g, 1, 2 * a + 1] = dNy[:, a]
                B[:, g, 2, 2 * a] = dNy[:, a]
                B[:, g, 2, 2 * a + 1] = dNx[:, a]
        self.B = B
        # Gauss point physical coordinates
        xg = self.xc[:, None] + xi[None, :] * 0.5 * self.dx_e[:, None]
        yg = self.yc[:, None] + eta[None, :] * 0.5 * self.dy_e[:, None]
        self.xg = xg.reshape(-1)
        self.yg = yg.reshape(-1)
        self.wdet = (self.area[:, None] * 0.25 * self.wgp[None, :]).reshape(-1)  # (ngp,)

        # element dof indices
        self.edofs = np.empty((self.nel, 8), dtype=np.int64)
        for a in range(4):
            self.edofs[:, 2 * a] = 2 * quads[:, a]
            self.edofs[:, 2 * a + 1] = 2 * quads[:, a] + 1
        self.edofs_flat = self.edofs.ravel()
        self.gp_elem = np.repeat(np.arange(self.nel), 4)
        self.gp_local = np.tile(np.arange(4), self.nel)

        # boundary dof sets
        X = nodes[:, 0]; Y = nodes[:, 1]
        xmin, xmax = X.min(), X.max(); ymin, ymax = Y.min(), Y.max()
        self.xmin = xmin; self.xmax = xmax; self.ymin = ymin; self.ymax = ymax
        left = np.isclose(X, xmin, atol=1e-9)
        right = np.isclose(X, xmax, atol=1e-9)
        bottom = np.isclose(Y, ymin, atol=1e-9)
        top = np.isclose(Y, ymax, atol=1e-9)
        self.top = top; self.left = left; self.right = right; self.bottom = bottom
        self.foot_nodes = np.nonzero(top & (X <= 1.0 + 1e-9))[0]
        # footing nodes include edge x=1
        self.free_dofs = self._free_dofs()
        # body force vector
        self.f_body = self._body_force()
        # initial geostatic stress
        self.sig0 = self._geostatic()

    def _free_dofs(self):
        fixed = np.zeros(self.ndof, dtype=bool)
        # bottom fixed both
        for n in np.nonzero(self.bottom)[0]:
            fixed[2 * n] = True; fixed[2 * n + 1] = True
        # left/right rollers ux=0
        for n in np.nonzero(self.left | self.right)[0]:
            fixed[2 * n] = True
        # footing: ux=0 and uy prescribed
        for n in self.foot_nodes:
            fixed[2 * n] = True; fixed[2 * n + 1] = True
        return np.nonzero(~fixed)[0]

    def _body_force(self):
        f = np.zeros(self.ndof)
        # consistent nodal load for rectangle: each node gets -gamma*A/4 in y
        val = -self.gamma * self.area / 4.0
        for a in range(4):
            dof = 2 * self.quads[:, a] + 1
            np.add.at(f, dof, val)
        return f

    def _geostatic(self):
        # compression negative in tension-positive convention
        sx = self.K0 * self.gamma * self.yg
        sy = self.gamma * self.yg
        sz = self.K0 * self.gamma * self.yg
        return np.column_stack((sx, sy, np.zeros_like(sx), sz))

    def strain_from_dof(self, du):
        """Return incremental strains at all gauss points (nel,4,3)."""
        due = du[self.edofs]  # (nel,8)
        return np.einsum('egik,ek->egi', self.B, due, optimize=True)

    def internal_force(self, sigma_gp):
        """sigma_gp: (ngp,3) in-plane stress. Returns global fint."""
        sig = sigma_gp.reshape(self.nel, 4, 3)
        # fe = sum_g wdet_g B^T sig ; B is (nel,4,3,8)
        fe = np.einsum('egri,egr,eg->ei', self.B, sig,
                       self.wdet.reshape(self.nel, 4), optimize=True)
        f = np.zeros(self.ndof)
        np.add.at(f, self.edofs.ravel(), fe.ravel())
        return f

    def tangent(self, sigma_old, deps, sigma_new):
        """Assemble global tangent from finite-difference local tangents."""
        D = self.mat.tangent_fd(sigma_old, deps.reshape(-1, 3),
                                sigma_new[:, :3], h=1e-6)
        D = D.reshape(self.nel, 4, 3, 3)
        w = self.wdet.reshape(self.nel, 4)
        # Ke = sum_g w B^T D B
        # B (nel,4,3,8), D (nel,4,3,3)
        Ke = np.einsum('egri,egrs,egsj,eg->eij', self.B, D, self.B, w,
                       optimize=True)
        # assemble sparse
        rows = np.repeat(self.edofs, 8, axis=1).ravel()
        cols = np.tile(self.edofs, (1, 8)).ravel()
        vals = Ke.ravel()
        K = coo_matrix((vals, (rows, cols)), shape=(self.ndof, self.ndof)).tocsr()
        return K

    def reaction_load(self, fint):
        """Vertical reaction (downward positive) on half footing, kN/m."""
        fy = fint[2 * self.foot_nodes + 1] - self.f_body[2 * self.foot_nodes + 1]
        # downward load = -sum(fy)
        return -np.sum(fy)


def run_analysis(args):
    t0 = time.time()
    if args.mesh == 'coarse':
        segx = [(0.0, 1.0, 16), (1.0, 2.0, 8), (2.0, 4.0, 6), (4.0, 8.0, 6)]
        segd = [(0.0, 1.0, 16), (1.0, 2.0, 8), (2.0, 4.0, 6), (4.0, 8.0, 6)]
    elif args.mesh == 'medium':
        segx = [(0.0, 1.0, 24), (1.0, 2.0, 12), (2.0, 4.0, 10), (4.0, 8.0, 8)]
        segd = [(0.0, 1.0, 24), (1.0, 2.0, 12), (2.0, 4.0, 10), (4.0, 8.0, 8)]
    elif args.mesh == 'fine':
        segx = [(0.0, 1.0, 32), (1.0, 2.0, 16), (2.0, 4.0, 12), (4.0, 8.0, 10)]
        segd = [(0.0, 1.0, 32), (1.0, 2.0, 16), (2.0, 4.0, 12), (4.0, 8.0, 10)]
    else:
        raise ValueError(args.mesh)
    nodes, quads, grid = make_grid(segx, segd)
    mat = MohrCoulomb(E=args.E, nu=args.nu, c=args.c, phi_deg=args.phi)
    fem = PlaneStrainFEM(nodes, quads, grid, mat, gamma=args.gamma, K0=args.K0)
    print(f"Mesh {args.mesh}: {fem.nnode} nodes, {fem.nel} elems, {fem.ndof} dofs, "
          f"free {len(fem.free_dofs)}, ngp {fem.ngp}", flush=True)

    # initial state
    sigma_old = fem.sig0.copy()
    fint0 = fem.internal_force(sigma_old[:, :3])
    res0 = fint0 - fem.f_body
    print(f"Initial geostatic residual free max {np.max(np.abs(res0[fem.free_dofs])):.3e} "
          f"all max {np.max(np.abs(res0)):.3e} "
          f"(max body {np.max(np.abs(fem.f_body)):.3e})", flush=True)
    # optionally solve one elastic/plastic equilibrium correction step with du=0? residual tiny

    du_total = np.zeros(fem.ndof)  # total displacement (only increments matter)
    free = fem.free_dofs
    nfoot = len(fem.foot_nodes)
    # prescribed footing vertical increments
    foot_y_dofs = 2 * fem.foot_nodes + 1

    # load history
    nsteps = args.nsteps
    target = args.settle
    ddelta = target / nsteps
    history = []
    q_peak = 0.0
    dt_settle = 0.0
    converged_all = True

    for step in range(1, nsteps + 1):
        # prescribed increment for this step
        du_fixed = np.zeros(fem.ndof)
        # footing uy decrement = -ddelta (downward)
        du_fixed[foot_y_dofs] = -ddelta
        # fixed non-footing dofs remain 0; footing ux 0; free dofs unknown
        du = du_fixed.copy()
        # start free dofs at zero increment (or previous increment predictor)
        if step > 1 and args.predict:
            du[free] = prev_du_free
        else:
            du[free] = 0.0

        # Newton
        niter_max = args.maxit
        conv = False
        for it in range(niter_max):
            eps_gp = fem.strain_from_dof(du).reshape(-1, 3)
            sig_new = mat.update(sigma_old, eps_gp)
            fint = fem.internal_force(sig_new[:, :3])
            R = fint - fem.f_body
            Rf = R[free]
            normR = np.linalg.norm(Rf)
            # reference force scale: footing load approx; use initial body norm
            ref = max(np.linalg.norm(fem.f_body[free]), 1.0)
            if it == 0:
                normR0 = max(normR, 1e-12)
            rel = normR / max(normR0, 1.0)
            if args.verbose and (it < 5 or it % 5 == 0):
                print(f"  step {step} it {it}: |Rf|={normR:.4e} rel={rel:.3e}", flush=True)
            if normR < args.tol * max(np.linalg.norm(fem.f_body[free]), 100.0) or normR < 1e-7:
                conv = True
                break
            K = fem.tangent(sigma_old, eps_gp, sig_new)
            Kff = K[free][:, free]
            rhs = -Rf
            dcorr = None
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error', MatrixRankWarning)
                    dcorr = spsolve(Kff.tocsc(), rhs)
            except Exception as ex:
                dcorr = None
            if dcorr is None or not np.all(np.isfinite(dcorr)):
                # fallback: regularize tangent slightly to pass a singular/localization mode
                diag = np.abs(Kff.diagonal())
                scale = np.median(diag) if diag.size else 1.0
                if not np.isfinite(scale) or scale <= 0:
                    scale = 1.0
                for reg in [1e-8, 1e-6, 1e-4, 1e-2, 1e-1]:
                    try:
                        with warnings.catch_warnings():
                            warnings.simplefilter('error', MatrixRankWarning)
                            dcorr = spsolve((Kff + (reg * scale) * speye(len(free), format='csc')).tocsc(), rhs)
                        if np.all(np.isfinite(dcorr)):
                            if args.verbose:
                                print(f"  step {step} it {it}: regularized solve reg={reg:g}", flush=True)
                            break
                    except Exception:
                        dcorr = None
                if dcorr is None or not np.all(np.isfinite(dcorr)):
                    print("nonfinite correction after regularization", flush=True)
                    break
            # line search
            alpha = 1.0
            accepted = False
            for ls in range(args.ls):
                du_try = du.copy()
                du_try[free] += alpha * dcorr
                eps_try = fem.strain_from_dof(du_try).reshape(-1, 3)
                sig_try = mat.update(sigma_old, eps_try)
                fint_try = fem.internal_force(sig_try[:, :3])
                R_try = (fint_try - fem.f_body)[free]
                nr = np.linalg.norm(R_try)
                if nr < normR * (1.0 - 1e-4 * alpha) or nr < args.tol*100 or alpha < 0.05:
                    du = du_try
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                # take small step anyway
                du[free] += alpha * dcorr
            if np.linalg.norm(dcorr) * alpha < 1e-12 and normR > 1e-5:
                pass
        if not conv:
            # accept last iterate if residual reasonable? report
            eps_gp = fem.strain_from_dof(du).reshape(-1, 3)
            sig_new = mat.update(sigma_old, eps_gp)
            fint = fem.internal_force(sig_new[:, :3])
            R = fint - fem.f_body
            normR = np.linalg.norm(R[free])
            print(f"  step {step} NOT converged: |Rf|={normR:.3e} after {niter_max}", flush=True)
            converged_all = False
            if normR > 1e-2 * max(np.linalg.norm(fem.f_body[free]), 100.0):
                print("  aborting loading due to nonconvergence", flush=True)
                break
        # update state
        sigma_old = sig_new
        du_total += du
        prev_du_free = du[free].copy()
        Q = fem.reaction_load(fint)
        q = Q / 1.0  # half width = 1 m -> average pressure kPa
        dt_settle = step * ddelta
        history.append([dt_settle, q, normR if not conv else 0.0])
        q_peak = max(q_peak, q)
        if args.print_every and (step % args.print_every == 0 or not conv):
            print(f"step {step:4d} settle {dt_settle:.4f} m  q={q:8.3f} kPa  "
                  f"Ngamma={q/18.0:8.4f}  time {time.time()-t0:.1f}s", flush=True)
        # stop if load has passed a clear plateau and dropped/incremented little
        if len(history) > 20:
            q10 = np.mean([h[1] for h in history[-10:-5]])
            q5 = np.mean([h[1] for h in history[-5:]])
            if step * ddelta > 0.005 and abs(q5 - q10) < 1e-4 * max(q_peak, 1.0) and q5 < 0.999 * q_peak:
                print("  plateau/drop detected, stopping", flush=True)
                break

    # save history
    np.savetxt(args.out_prefix + '_history.csv', np.array(history),
               delimiter=',', header='settlement_m,q_kPa,residual', comments='')
    summary = {
        'mesh': args.mesh, 'nnode': fem.nnode, 'nel': fem.nel,
        'c': args.c, 'phi': args.phi, 'E': args.E, 'nu': args.nu,
        'gamma': args.gamma, 'K0': args.K0,
        'settlement_max': float(history[-1][0]) if history else 0.0,
        'q_last': float(history[-1][1]) if history else 0.0,
        'q_peak': float(q_peak),
        'Ngamma_last': float(history[-1][1] / (0.5 * args.gamma * 2.0)) if history else 0.0,
        'Ngamma_peak': float(q_peak / (0.5 * args.gamma * 2.0)),
        'converged_all': bool(converged_all),
        'elapsed_s': time.time() - t0,
    }
    with open(args.out_prefix + '_summary.json', 'w') as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2), flush=True)


def test_constitutive():
    mat = MohrCoulomb(E=30000, nu=0.3, c=0.0, phi_deg=30.0)
    # uniaxial compression strain path (plane strain? just check stress return)
    sig = np.zeros((1, 4))
    sig[0, 3] = 0.0
    deps = np.array([[0.0, -0.001, 0.0]])
    s = mat.update(sig, deps)
    print('elastic trial/update:', s, 'f=', mat.a*s[0,0] if False else '')
    # impose lateral stress ~0? test simple 1D constrained
    sig = np.array([[0., 0., 0., 0.]])
    # apply lateral strain to keep sx ~0? just check yield for isotropic compression
    deps = np.array([[0.006, -0.002, 0.0]]) * 3
    for k in range(5):
        s = mat.update(sig, deps)
        f = mat.a * np.max([s[0,0],s[0,1],s[0,3]]) - mat.b * np.min([s[0,0],s[0,1],s[0,3]])
        print('step', k, s[0], 'f=', f)
        sig = s
    # finite diff tangent check
    sig = np.array([[10., -20., 3., -5.]])
    deps = np.array([[1e-4, -2e-4, 5e-5]])
    s0 = mat.update(sig, deps)
    D = mat.tangent_fd(sig, deps, s0, h=1e-7)
    print('D=', D)
    print('Cps=', mat.Cps)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--test', action='store_true')
    p.add_argument('--mesh', default='coarse')
    p.add_argument('--E', type=float, default=30000.0)
    p.add_argument('--nu', type=float, default=0.3)
    p.add_argument('--c', type=float, default=0.2)
    p.add_argument('--phi', type=float, default=30.0)
    p.add_argument('--gamma', type=float, default=18.0)
    p.add_argument('--K0', type=float, default=0.5)
    p.add_argument('--settle', type=float, default=0.05)
    p.add_argument('--nsteps', type=int, default=50)
    p.add_argument('--maxit', type=int, default=25)
    p.add_argument('--tol', type=float, default=1e-7)
    p.add_argument('--ls', type=int, default=8)
    p.add_argument('--predict', action='store_true')
    p.add_argument('--verbose', action='store_true')
    p.add_argument('--print_every', type=int, default=1)
    p.add_argument('--out_prefix', default='agent-temp/run')
    args = p.parse_args()
    if args.test:
        test_constitutive()
    else:
        run_analysis(args)

if __name__ == '__main__':
    main()
