"""Plane-strain Mohr-Coulomb elastoplastic FE for a smooth rigid strip footing
on cohesionless sand with self-weight.

Units: kN, m, kPa. Tension positive.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import time
import json
import sys

# ---------------- Material and geometry parameters ----------------
E = 40000.0          # kPa
nu = 0.3
phi = np.deg2rad(35.0)
c = 0.10             # kPa small numerical cohesion
gamma = 18.0         # kN/m3
B = 2.0              # full footing width
halfB = B / 2.0

# plane strain elasticity
fac = E / ((1.0 + nu) * (1.0 - 2.0 * nu))
D = fac * np.array([[1.0 - nu, nu, 0.0],
                    [nu, 1.0 - nu, 0.0],
                    [0.0, 0.0, (1.0 - 2.0 * nu) / 2.0]])
G = E / (2.0 * (1.0 + nu))
K2D = E / (2.0 * (1.0 + nu) * (1.0 - 2.0 * nu))
sinp = np.sin(phi)
cosp = np.cos(phi)


def make_grid(grade=1.55, nx_fine=20, ny_fine=30, xmax=10.0, depth=10.0,
              fine_x=1.0, fine_y=2.0):
    """Structured rectangular Q4 grid, graded away from the footing.

    x_nodes: 0..xmax, with spacing fine near 0..fine_x then geometrically growing
    y_nodes: -depth..0, fine near top 0..-fine_y then growing downwards
    Returns x, y and element connectivity arrays implicitly via grid shape.
    """
    # x nodes from 0 to fine_x uniform, then geometric to xmax
    xfine = np.linspace(0.0, fine_x, nx_fine + 1)
    rem = xmax - fine_x
    hs = []
    h0 = fine_x / nx_fine
    # choose growth so that sum of geometric series reaches rem
    n = 1
    while True:
        r = grade
        # find n and scaled h0? Use fixed ratio r starting from h0, grow until sum >= rem
        hs_arr = h0 * r ** np.arange(0, 200)
        cs = np.cumsum(hs_arr)
        idx = np.searchsorted(cs, rem)
        if idx < len(hs_arr):
            # scale last? just use n=idx+1 and adjust so sum exactly rem by scaling all hs? 
            sizes = h0 * r ** np.arange(idx + 1)
            sizes = sizes * (rem / sizes.sum())
            break
        n += 1
        if n > 10:
            sizes = np.full(20, rem / 20)
            break
    x = np.concatenate([xfine, fine_x + np.cumsum(sizes)])
    x[-1] = xmax

    # y nodes from -depth to 0 with finer top
    ytop = np.linspace(-fine_y, 0.0, ny_fine + 1)  # increasing
    remy = depth - fine_y
    h0y = fine_y / ny_fine
    sizesy = h0y * grade ** np.arange(0, 200)
    csy = np.cumsum(sizesy)
    idx = np.searchsorted(csy, remy)
    sizesy = h0y * grade ** np.arange(idx + 1)
    sizesy = sizesy * (remy / sizesy.sum())
    # from -depth up to -fine_y
    ybottom = -depth + np.concatenate([[0.0], np.cumsum(sizesy)])
    y = np.concatenate([ybottom[:-1], ytop])  # ensure -fine_y only once
    # Actually ybottom ends at -fine_y (approx), ytop starts at -fine_y
    y[-len(ytop):] = ytop
    y[0] = -depth
    y[-1] = 0.0
    return x, y


def build_mesh(x, y):
    nx = len(x) - 1
    ny = len(y) - 1
    nnode = (nx + 1) * (ny + 1)
    # node id = j*(nx+1)+i
    # element connectivity [n1,n2,n3,n4] with ccw: (i,j),(i+1,j),(i+1,j+1),(i,j+1)
    elems = np.zeros((nx * ny, 4), dtype=np.int64)
    e = 0
    for j in range(ny):
        for i in range(nx):
            n1 = j * (nx + 1) + i
            n2 = j * (nx + 1) + i + 1
            n3 = (j + 1) * (nx + 1) + i + 1
            n4 = (j + 1) * (nx + 1) + i
            elems[e] = [n1, n2, n3, n4]
            e += 1
    X = np.zeros(nnode)
    Y = np.zeros(nnode)
    for j in range(ny + 1):
        for i in range(nx + 1):
            n = j * (nx + 1) + i
            X[n] = x[i]
            Y[n] = y[j]
    return elems, X, Y, nx, ny, nnode


def precompute_B(elems, X, Y):
    """Precompute B at 2x2 Gauss points and dV weights.
    Returns B (ne,4,3,8), w (ne,4), gauss weights sum etc.
    """
    ne = len(elems)
    xi = np.array([-1.0, 1.0, 1.0, -1.0]) / np.sqrt(3.0)
    eta = np.array([-1.0, -1.0, 1.0, 1.0]) / np.sqrt(3.0)
    # shape function node natural coords
    xin = np.array([-1.0, 1.0, 1.0, -1.0])
    etan = np.array([-1.0, -1.0, 1.0, 1.0])
    B = np.zeros((ne, 4, 3, 8))
    w = np.zeros((ne, 4))
    coords = np.stack([X[elems], Y[elems]], axis=-1)  # ne,4,2
    for g in range(4):
        Nxi = 0.25 * xin * (1.0 + etan * eta[g])
        Neta = 0.25 * etan * (1.0 + xin * xi[g])
        # Jacobian for each element: [[dx/dxi, dy/dxi],[dx/deta, dy/deta]]
        # dx/dxi = sum_l dN_l/dxi * x_l
        dxdxi = np.einsum('l,el->e', Nxi, coords[:, :, 0])
        dydxi = np.einsum('l,el->e', Nxi, coords[:, :, 1])
        dxdeta = np.einsum('l,el->e', Neta, coords[:, :, 0])
        dydeta = np.einsum('l,el->e', Neta, coords[:, :, 1])
        detJ = dxdxi * dydeta - dxdeta * dydxi
        # derivatives w.r.t x,y: [dN/dx,dN/dy] = J^{-1}^T? 
        # dN/dxi = dN/dx dx/dxi + dN/dy dy/dxi
        # => [dN/dx,dN/dy] = [dN/dxi,dN/deta] * J^{-1}
        invJ = np.zeros((ne, 2, 2))
        invJ[:, 0, 0] = dydeta / detJ
        invJ[:, 0, 1] = -dydxi / detJ
        invJ[:, 1, 0] = -dxdeta / detJ
        invJ[:, 1, 1] = dxdxi / detJ
        dN_dx = np.zeros((ne, 4))
        dN_dy = np.zeros((ne, 4))
        for l in range(4):
            # dN/dx = dN/dxi*invJ[0,0]+dN/deta*invJ[1,0]? 
            # row vector [dN/dxi, dN/deta] times invJ -> components
            dN_dx[:, l] = Nxi[l] * invJ[:, 0, 0] + Neta[l] * invJ[:, 1, 0]
            dN_dy[:, l] = Nxi[l] * invJ[:, 0, 1] + Neta[l] * invJ[:, 1, 1]
        for l in range(4):
            B[:, g, 0, 2 * l] = dN_dx[:, l]
            B[:, g, 1, 2 * l + 1] = dN_dy[:, l]
            B[:, g, 2, 2 * l] = dN_dy[:, l]
            B[:, g, 2, 2 * l + 1] = dN_dx[:, l]
        w[:, g] = detJ  # gauss weight =1
    return B, w


def return_map(sig_tr):
    """Vectorized plane-strain Mohr-Coulomb return mapping (associated flow).

    Plane strain with sigma_zz intermediate gives the 2D invariant yield
    function g = R + p sin(phi) - c cos(phi) <= 0, where
    p=(sxx+syy)/2, R=sqrt(((sxx-syy)/2)^2+txy^2).
    Tension positive.  If the trial point projects beyond the cone apex
    (R_new <= 0), return to the apex R=0, p=c*cot(phi).
    Returns sig_new, algorithmic tangent Dep, yielded bool.
    """
    orig_shape = sig_tr.shape[:-1]
    x = sig_tr.reshape(-1, 3)
    n = x.shape[0]
    sxx = x[:, 0]
    syy = x[:, 1]
    txy = x[:, 2]
    p = 0.5 * (sxx + syy)
    s = 0.5 * (sxx - syy)
    R = np.sqrt(s * s + txy * txy)
    g = R + p * sinp - c * cosp
    yielded = g > 1e-10
    sig_new = x.copy()
    Dep = np.zeros((n, 3, 3))
    Dep[...] = D

    if np.any(yielded):
        idxy = np.where(yielded)[0]
        pt = p[idxy]
        st = s[idxy]
        tt = txy[idxy]
        Rt = R[idxy]
        gt = g[idxy]
        Rt_safe = np.maximum(Rt, 1e-100)
        us = st / Rt_safe
        ut = tt / Rt_safe
        A = G + K2D * sinp * sinp
        lam = gt / A
        Rn = Rt - G * lam
        pn = pt - K2D * sinp * lam

        apex = Rn <= 0.0
        p_apex = c * cosp / sinp if c > 0.0 else 0.0
        # non-apex face return
        face = ~apex
        if np.any(face):
            if_idx = idxy[face]
            Rnf = Rn[face]
            pnf = pn[face]
            usf = us[face]
            utf = ut[face]
            Rtf = Rt_safe[face]
            sn = Rnf * usf
            tn = Rnf * utf
            sig_new[if_idx, 0] = pnf + sn
            sig_new[if_idx, 1] = pnf - sn
            sig_new[if_idx, 2] = tn
            rp = Rnf / Rtf
            alpha = G / A
            gam = K2D / A
            a_pp = 1.0 - gam * sinp * sinp
            a_pR = -gam * sinp
            a_Rp = -alpha * sinp
            a_RR = 1.0 - alpha
            m = len(if_idx)
            Jy = np.zeros((m, 3, 3))
            Jy[:, 0, 0] = a_pp
            Jy[:, 0, 1] = a_pR * usf
            Jy[:, 0, 2] = a_pR * utf
            Jy[:, 1, 0] = usf * a_Rp
            Jy[:, 1, 1] = a_RR * usf * usf + rp * utf * utf
            Jy[:, 1, 2] = usf * utf * (a_RR - rp)
            Jy[:, 2, 0] = utf * a_Rp
            Jy[:, 2, 1] = usf * utf * (a_RR - rp)
            Jy[:, 2, 2] = a_RR * utf * utf + rp * usf * usf
            T = np.array([[0.5, 0.5, 0.0],
                          [0.5, -0.5, 0.0],
                          [0.0, 0.0, 1.0]])
            Tinv = np.array([[1.0, 1.0, 0.0],
                             [1.0, -1.0, 0.0],
                             [0.0, 0.0, 1.0]])
            Jx = Tinv[None, :, :] @ Jy @ T[None, :, :]
            Dep[if_idx] = Jx @ D[None, :, :]
        if np.any(apex):
            ia = idxy[apex]
            sig_new[ia, 0] = p_apex
            sig_new[ia, 1] = p_apex
            sig_new[ia, 2] = 0.0
            # Mapping onto a fixed apex point is locally constant -> zero tangent;
            # use a tiny regularization tangent for numerical conditioning only
            Dep[ia] = 1e-4 * D

    return sig_new.reshape(orig_shape + (3,)), Dep.reshape(orig_shape + (3, 3)), yielded.reshape(orig_shape)


class Model:
    def __init__(self, x, y, c_val=None):
        global c
        if c_val is not None:
            c = c_val
        self.x = x
        self.y = y
        self.elems, self.X, self.Y, self.nx, self.ny, self.nnode = build_mesh(x, y)
        self.ne = len(self.elems)
        self.B, self.w = precompute_B(self.elems, self.X, self.Y)
        # global dof indices per element (ne,8)
        dofs = np.zeros((self.ne, 8), dtype=np.int64)
        for i in range(4):
            dofs[:, 2 * i] = 2 * self.elems[:, i]
            dofs[:, 2 * i + 1] = 2 * self.elems[:, i] + 1
        self.edofs = dofs
        self.ndof = 2 * self.nnode
        # precompute sparse assembly row/col indices
        self.rows = np.repeat(dofs, 8, axis=1).ravel()
        self.cols = np.tile(dofs, (1, 8)).ravel()
        # body force vector (gravity downward, y coordinate upward)
        self.fbody = np.zeros(self.ndof)
        area = np.abs(self.w.sum(axis=1))  # element area
        for i in range(4):
            np.add.at(self.fbody, 2 * self.elems[:, i] + 1, -gamma * area / 4.0)

    def assemble(self, sig_gp, Dep_gp, need_K=True):
        # internal force = sum_gp B^T sigma w
        # sig_gp (ne,4,3), Dep_gp (ne,4,3,3), B (ne,4,3,8), w (ne,4)
        fe = np.einsum('egab,ega,eg->eb', self.B, sig_gp, self.w)
        f = np.zeros(self.ndof)
        np.add.at(f, self.edofs, fe)
        if not need_K:
            return f, None
        DB = np.einsum('egac,egcd->egad', Dep_gp, self.B)  # (ne,4,3,8)
        Ke = np.einsum('egab,egad,eg->ebd', self.B, DB, self.w)  # (ne,8,8)
        data = Ke.ravel()
        K = sp.coo_matrix((data, (self.rows, self.cols)),
                          shape=(self.ndof, self.ndof)).tocsr()
        return f, K

    def solve_gravity(self):
        # linear elastic gravity step
        ngp = self.w.shape[1]
        sig0gp = np.zeros((self.ne, ngp, 3))
        Dep = np.zeros((self.ne, ngp, 3, 3)); Dep[...] = D
        # stiffness elastic
        f, K = self.assemble(sig0gp, Dep, need_K=True)
        # f is zero; we need K only
        # BC
        fixed = self.get_fixed_dofs(gravity=True)
        free = np.setdiff1d(np.arange(self.ndof), fixed)
        u = np.zeros(self.ndof)
        rhs = self.fbody[free]
        Kff = K[free][:, free]
        u[free] = spla.spsolve(Kff, rhs)
        # compute strains and stresses at gp
        ug = u[self.edofs]  # ne,8
        eps = np.einsum('egab,eb->ega', self.B, ug)  # ne,4,3
        sig = np.einsum('ac,egc->ega', D, eps)
        # store
        self.u_g = u
        self.sig_g = sig.copy()
        # check K0
        ii = np.argmin(np.abs(self.y - (-2.0)))  # maybe
        return u, sig, f, K

    def get_fixed_dofs(self, gravity=False):
        fixed = set()
        nx, ny = self.nx, self.ny
        # bottom j=0 fix both
        for i in range(nx + 1):
            n = 0 * (nx + 1) + i
            fixed.add(2 * n); fixed.add(2 * n + 1)
        # left symmetry i=0 ux=0
        for j in range(ny + 1):
            n = j * (nx + 1) + 0
            fixed.add(2 * n)
        # right roller i=nx ux=0
        for j in range(ny + 1):
            n = j * (nx + 1) + nx
            fixed.add(2 * n)
        return np.array(sorted(fixed), dtype=np.int64)

    def top_footing_nodes(self):
        nx, ny = self.nx, self.ny
        j = ny
        ids = []
        for i in range(nx + 1):
            if self.x[i] <= halfB + 1e-9:
                n = j * (nx + 1) + i
                ids.append(n)
        return np.array(ids, dtype=np.int64)

    def run_loading(self, d_disp_list, tol=1e-6, maxit=30, verbose=True,
                    use_line_search=False):
        """Displacement-controlled loading. d_disp_list: list of footing
        displacement increments (negative downward)."""
        fixed_base = set(self.get_fixed_dofs().tolist())
        foot_nodes = self.top_footing_nodes()
        foot_uy = 2 * foot_nodes + 1
        # top footing uy are prescribed, not fixed in base list; remove from fixed solve
        # Actually they are constrained with imposed values, handled separately.
        # fixed_base contains bottom/left/right only.
        u_prev = self.u_g.copy()
        sig_prev = self.sig_g.copy()
        reaction_prev = 0.0
        records = []
        total_disp = 0.0
        u = u_prev.copy()
        sig_cur = sig_prev.copy()
        # initial reaction from gravity = 0 (top free)
        for step, ddisp in enumerate(d_disp_list):
            t0 = time.time()
            u_prev = u.copy()
            sig_prev = sig_cur.copy()
            # prescribe footing vertical increment
            du_presc = np.zeros(self.ndof)
            # trial update for footing nodes: set total uy relative to u_prev
            # We solve for incremental displacement d from u_prev, with d_uy = -ddisp at foot
            # Build Dirichlet values for this step relative to u_prev
            presc_vals = np.zeros(len(foot_uy))
            presc_vals[:] = -ddisp
            # Newton on incremental displacement d (dof vector), starting with prescribed values
            d = np.zeros(self.ndof)
            d[foot_uy] = presc_vals
            # fixed dofs (base) stay 0 in d
            # solve free dofs
            constrained = np.zeros(self.ndof, dtype=bool)
            constrained[foot_uy] = True
            constrained[list(fixed_base)] = True
            free = np.where(~constrained)[0]
            # Newton iterations
            converged = False
            for it in range(maxit):
                u_try = u_prev + d
                ue = u_try[self.edofs]
                eps_inc = np.einsum('egab,eb->ega', self.B, ue)
                eps_inc_g = np.einsum('egab,eb->ega', self.B, (u_prev + 0.0)[self.edofs])
                # strain increment from previous converged state
                strain_d = np.einsum('egab,eb->ega', self.B, d[self.edofs])
                # Wait B*d gives total strain increment from prev state since d is total increment
                sig_tr = sig_prev + np.einsum('ac,egc->ega', D, strain_d)
                sig_new, Dep, yld = return_map(sig_tr)
                dsig = sig_new - sig_prev
                f_int, K = self.assemble(dsig, Dep, need_K=True)
                # residual on free dofs (external increment = 0 there)
                res = f_int[free]
                # convergence based on residual force relative to total load scale
                load_scale = max(1.0, abs(reaction_prev) + np.linalg.norm(f_int[foot_uy]))
                if np.linalg.norm(res) < tol * load_scale or np.linalg.norm(res) < 1e-9:
                    converged = True
                    break
                Kff = K[free][:, free]
                # solve Kff dd = -res
                try:
                    dd = spla.spsolve(Kff, -res)
                except Exception as ex:
                    dd = spla.lsqr(Kff, -res, atol=1e-10, btol=1e-10)[0]
                if not np.all(np.isfinite(dd)):
                    break
                # Full Newton step is used by default.  A mild backtracking
                # safeguard is only applied if the residual grows dramatically
                # (use_line_search=True enables it).
                alpha = 1.0
                if use_line_search:
                    base_norm = np.linalg.norm(res)
                    best_alpha = 1.0
                    best_norm = base_norm * 100.0
                    accepted = False
                    for ls in range(4):
                        d_try = d.copy()
                        d_try[free] += alpha * dd
                        strain_try = np.einsum('egab,eb->ega', self.B, d_try[self.edofs])
                        sig_tr_try = sig_prev + np.einsum('ac,egc->ega', D, strain_try)
                        sig_try, Dep_try, _ = return_map(sig_tr_try)
                        dsig_try = sig_try - sig_prev
                        f_try, _ = self.assemble(dsig_try, Dep_try, need_K=False)
                        nrm = np.linalg.norm(f_try[free])
                        if nrm < best_norm:
                            best_norm = nrm
                            best_alpha = alpha
                        if nrm < base_norm:
                            accepted = True
                            break
                        alpha *= 0.5
                    if not accepted:
                        alpha = best_alpha if best_norm < base_norm else 1.0
                d[free] += alpha * dd
            if not converged:
                # evaluate final residual
                strain_d = np.einsum('egab,eb->ega', self.B, d[self.edofs])
                sig_tr = sig_prev + np.einsum('ac,egc->ega', D, strain_d)
                sig_new, Dep, yld = return_map(sig_tr)
                f_int, K = self.assemble(sig_new - sig_prev, Dep, need_K=False)
                resnorm = np.linalg.norm(f_int[free])
                if verbose:
                    print(f"  step {step}: NOT converged it={it} res={resnorm:.3g} maxit")
            # accept step
            u = u_prev + d
            strain_d = np.einsum('egab,eb->ega', self.B, d[self.edofs])
            sig_tr = sig_prev + np.einsum('ac,egc->ega', D, strain_d)
            sig_new, Dep, yld = return_map(sig_tr)
            sig_cur = sig_new
            # compute reaction total from sig_cur - sig_g
            dsig_tot = sig_cur - self.sig_g
            f_tot, _ = self.assemble(dsig_tot, Dep, need_K=False)
            reaction = -np.sum(f_tot[foot_uy])  # positive downward load (kN per m)
            q = reaction / halfB  # half-width 1 m
            n_yield = int(np.sum(yld))
            total_disp += ddisp
            records.append({
                'step': step, 'disp': total_disp, 'disp_inc': ddisp,
                'q': float(q), 'reaction': float(reaction),
                'n_yield_gp': n_yield, 'n_gp': int(self.ne * self.w.shape[1]),
                'it': it + 1, 'converged': bool(converged),
                'res': float(np.linalg.norm(f_int[free])) if not converged else 0.0,
                'wall': time.time() - t0
            })
            if verbose:
                print(f"step {step:3d} disp={total_disp:.4f} q={q:8.2f} kPa yield={n_yield:5d}/{self.ne*self.w.shape[1]} it={it+1} conv={converged} time={time.time()-t0:.2f}s", flush=True)
        return records, sig_cur, u


if __name__ == '__main__':
    # quick small test
    t0 = time.time()
    x, y = make_grid(grade=1.5, nx_fine=12, ny_fine=16, xmax=8.0, depth=8.0,
                     fine_x=1.0, fine_y=2.0)
    print('grid', len(x)-1, len(y)-1, 'nodes', len(x)*len(y), 'time', time.time()-t0)
    m = Model(x, y)
    print('elems', m.ne, 'dofs', m.ndof, 'precompute', time.time()-t0)
    u_g, sig_g, f, K = m.solve_gravity()
    # check stresses at some depth along x=0 and x=0.5
    # compute gp coordinates? just inspect element gp stresses averaged
    print('gravity done', time.time()-t0)
    # print average sigyy vs depth for elements near x=0
    # find elements adjacent top? use element centroids not stored; just print min/max
    print('sig_g sample min/max syy', sig_g[...,1].min(), sig_g[...,1].max())
    # Run loading
    dlist = [0.002]*5 + [0.005]*10 + [0.01]*10
    recs, sig_cur, u = m.run_loading(dlist, tol=1e-5, maxit=25)
    qmax = max(r['q'] for r in recs)
    print('qmax small test', qmax, 'time', time.time()-t0)
