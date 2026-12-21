"""Plane-strain elastoplastic FE for smooth strip footing on weightless c-phi soil.
Small-strain, 3-node triangles (CST), elastic-perfectly plastic Mohr-Coulomb,
associated flow, surcharge applied first then displacement-controlled footing.
"""
import os, sys, json, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# ---------------- problem parameters ----------------
C_COH = 10.0          # kPa
PHI_DEG = 20.0
E_MOD = 20000.0       # kPa
NU = 0.3
Q_SUR = 10.0          # kPa
HALF_B = 1.0          # m (full footing B=2 m, symmetry half)
GAMMA = 0.0

lam = E_MOD * NU / ((1.0 + NU) * (1.0 - 2.0 * NU))
mu = E_MOD / (2.0 * (1.0 + NU))
phi = np.deg2rad(PHI_DEG)
sphi = np.sin(phi)
cphi = np.cos(phi)

# elastic 4x3 constitutive matrix mapping [exx, eyy, gxy] (ezz=0) to
# [sxx, syy, szz, sxy]
C4x3 = np.array([
    [lam + 2*mu, lam, 0.0],
    [lam, lam + 2*mu, 0.0],
    [lam, lam, 0.0],
    [0.0, 0.0, mu],
], dtype=float)

# 3x3 elastic matrix in principal normal-stress space
C3 = np.full((3, 3), lam, dtype=float)
C3 += 2.0 * mu * np.eye(3)


def return_map(sig_tr, tol=1e-10):
    """Vectorised Mohr-Coulomb associated return mapping.

    sig_tr : (N,4) [sxx,syy,szz,sxy], tension positive.
    Returns sig_new (N,4), plastic flag (N,).
    """
    N = sig_tr.shape[0]
    T = np.zeros((N, 3, 3))
    T[:, 0, 0] = sig_tr[:, 0]
    T[:, 1, 1] = sig_tr[:, 1]
    T[:, 2, 2] = sig_tr[:, 2]
    T[:, 0, 1] = T[:, 1, 0] = sig_tr[:, 3]
    w, V = np.linalg.eigh(T)  # ascending eigenvalues
    # descending principal stresses and corresponding eigenvectors
    p_tr = np.stack([w[:, 2], w[:, 1], w[:, 0]], axis=1)
    Vd = np.stack([V[:, :, 2], V[:, :, 1], V[:, :, 0]], axis=2)

    f = p_tr[:, 0] - p_tr[:, 2] + sphi * (p_tr[:, 0] + p_tr[:, 2]) - 2.0 * C_COH * cphi
    plast = f > tol
    sig_new = sig_tr.copy()
    if not np.any(plast):
        return sig_new, plast

    idx = np.where(plast)[0]
    p = p_tr[idx]
    Vp = Vd[idx]
    fp = f[idx]

    # Fast path: single active face (1,3) in descending ordering
    n13 = np.array([1.0 + sphi, 0.0, -(1.0 - sphi)])
    # C3 @ n13
    Cn13 = C3 @ n13
    H = float(n13 @ Cn13)
    dlam = fp / H
    p_new = p - dlam[:, None] * Cn13[None, :]

    ok = (p_new[:, 0] >= p_new[:, 1] - 1e-9) & (p_new[:, 1] >= p_new[:, 2] - 1e-9)
    if np.any(ok):
        ii = idx[ok]
        pn = p_new[ok]
        Vv = Vp[ok]
        S = np.einsum('nij,nj,nkj->nik', Vv, pn, Vv)
        sig_new[ii, 0] = S[:, 0, 0]
        sig_new[ii, 1] = S[:, 1, 1]
        sig_new[ii, 2] = S[:, 2, 2]
        sig_new[ii, 3] = S[:, 0, 1]

    # Fallback active-set projection for edge/corner cases (or any invalid)
    bad = ~ok
    if np.any(bad):
        bidx = idx[bad]
        bp = p[bad]
        bV = Vp[bad]
        bf = fp[bad]
        pairs = [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
        normals = []
        for (i, j) in pairs:
            nv = np.zeros(3)
            nv[i] = 1.0 + sphi
            nv[j] = -(1.0 - sphi)
            normals.append(nv)
        normals = np.array(normals)  # (6,3)
        Cnorm = normals @ C3.T  # (6,3) = C n_k if symmetric
        G6 = normals @ Cnorm.T  # (6,6)

        def f_faces(pv):
            return np.array([(1+sphi)*pv[i] - (1-sphi)*pv[j] - 2*C_COH*cphi for (i, j) in pairs])

        for e in range(len(bidx)):
            ptr = bp[e]
            fptr = f_faces(ptr)
            active = [int(np.argmax(fptr))]
            pfin = None
            for it in range(20):
                A = active
                m = len(A)
                GA = G6[np.ix_(A, A)]
                fA = fptr[A].copy()
                # RHS should be f_k(p_tr) evaluated for active faces
                dls = np.linalg.solve(GA, fA)
                if np.any(dls < -1e-12):
                    # drop most negative multiplier face
                    k = int(np.argmin(dls))
                    active.pop(k)
                    if len(active) == 0:
                        active = [int(np.argmax(fptr))]
                    continue
                pfin = ptr - np.sum(dls[:, None] * Cnorm[A], axis=0)
                ffin = f_faces(pfin)
                if np.max(ffin) > 1e-8:
                    # add most violated face if not active
                    jnew = int(np.argmax(ffin))
                    if jnew in active:
                        # numerical; accept
                        break
                    active.append(jnew)
                    continue
                break
            if pfin is None:
                pfin = ptr
            # map back
            Vv = bV[e]
            S = Vv @ np.diag(pfin) @ Vv.T
            ei = bidx[e]
            sig_new[ei, 0] = S[0, 0]
            sig_new[ei, 1] = S[1, 1]
            sig_new[ei, 2] = S[2, 2]
            sig_new[ei, 3] = S[0, 1]

    return sig_new, plast


def geometric_nodes(length, d0, n, from_right=False):
    """n elements from 0 to length with first element d0 at the dense end.
    If from_right False: dense at 0, grows toward length; return increasing x.
    If from_right True: dense at length, grows toward 0; return increasing x."""
    # solve r for d0 * (r^n - 1)/(r - 1) = length
    if abs(d0 * n - length) < 1e-9:
        dx = np.full(n, d0)
    else:
        lo, hi = 0.5, 2.0
        # find bracket
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            s = d0 * (mid**n - 1.0) / (mid - 1.0)
            if s < length:
                lo = mid
            else:
                hi = mid
        r = 0.5 * (lo + hi)
        dx = d0 * r ** np.arange(n)
    if from_right:
        # dx[i] is distance from dense end (at length) going left
        right_nodes = length - np.concatenate([[0.0], np.cumsum(dx)])
        return np.sort(right_nodes)
    else:
        return np.concatenate([[0.0], np.cumsum(dx)])


def build_mesh(L=10.0, H=8.0, n1=20, d0x=0.05, n2=28, ny=35, d0y=0.05):
    """Structured triangular mesh, graded toward surface and footing edge.
    x: [0,1] dense uniform-ish (d0x at right edge? we use geom from right)
       then [1,L] geometric growing right.
    y: from 0 down to -H geometric growing depth.
    Returns nodes, tris, top_x_idx, top_y0_idx etc.
    """
    # x left segment [0,1]: encode as two mirror? For now geometric dense at x=1 from right
    xs1 = geometric_nodes(1.0, d0x, n1, from_right=True)  # in [0,1], dense at 1
    xs2 = 1.0 + geometric_nodes(L - 1.0, d0x, n2)  # dense at 1
    xs = np.concatenate([xs1[:-1], xs2])
    # y: depth from 0 to H geometric; nodes y=-depth increasing depth
    dep = geometric_nodes(H, d0y, ny)  # 0..H dense at 0
    ys = -dep[::-1]  # increasing from -H to 0
    nx = len(xs)
    ny_nodes = len(ys)
    X, Y = np.meshgrid(xs, ys)  # shape (ny_nodes, nx)
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    # elements
    tris = []
    def nid(j, i):
        return j * nx + i
    for j in range(ny_nodes - 1):
        for i in range(nx - 1):
            n00 = nid(j, i)
            n10 = nid(j, i + 1)
            n01 = nid(j + 1, i)
            n11 = nid(j + 1, i + 1)
            # CCW orientation: lower-left n00, lower-right n10, upper-right n11, upper-left n01
            tris.append([n00, n10, n11])
            tris.append([n00, n11, n01])
    tris = np.array(tris, dtype=np.int64)
    return nodes, tris, xs, ys


def segment_nodes(a, b, n, h0=None):
    """Nodes in [a,b] (excluding b), uniform if h0 is None otherwise
    geometric with first element h0 at a."""
    length = b - a
    if h0 is None or abs(n * h0 - length) < 1e-9:
        dx = np.full(n, length / n)
    else:
        # solve h0*(r^n-1)/(r-1)=length
        lo, hi = 0.5, 2.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            s = h0 * (mid**n - 1.0) / (mid - 1.0)
            if s < length:
                lo = mid
            else:
                hi = mid
        r = 0.5 * (lo + hi)
        dx = h0 * r ** np.arange(n)
        # normalize tiny residual
        dx *= length / dx.sum()
    return a + np.concatenate([[0.0], np.cumsum(dx)[:-1]])


def build_mesh2(L=10.0, H=8.0, scale=1.0):
    """Piecewise graded structured mesh refined in the footing/slip-line zone."""
    s = scale
    # x segments: (a, b, n, h0 or None)
    xsegs = [
        (0.0, 1.0, int(32*s), None),
        (1.0, 2.0, int(26*s), 0.025),
        (2.0, 4.0, int(18*s), 0.06),
        (4.0, L, int(12*s), 0.14),
    ]
    xs = []
    for (a, b, n, h0) in xsegs:
        n = max(n, 2)
        xs.append(segment_nodes(a, b, n, h0))
    xs.append(np.array([L]))
    xs = np.concatenate(xs)
    # depth segments from surface downward (dense at top)
    ysegs = [
        (0.0, 1.0, int(28*s), None),
        (1.0, 2.0, int(16*s), 0.05),
        (2.0, 4.0, int(14*s), 0.09),
        (4.0, H, int(8*s), 0.25),
    ]
    dep = []
    for (a, b, n, h0) in ysegs:
        n = max(n, 2)
        dep.append(segment_nodes(a, b, n, h0))
    dep.append(np.array([H]))
    dep = np.concatenate(dep)  # 0 at surface to H at bottom
    ys = -dep[::-1]  # increasing from -H to 0
    nx = len(xs)
    ny_nodes = len(ys)
    X, Y = np.meshgrid(xs, ys)
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    tris = []
    def nid(j, i):
        return j * nx + i
    for j in range(ny_nodes - 1):
        for i in range(nx - 1):
            n00 = nid(j, i)
            n10 = nid(j, i + 1)
            n01 = nid(j + 1, i)
            n11 = nid(j + 1, i + 1)
            tris.append([n00, n10, n11])
            tris.append([n00, n11, n01])
    tris = np.array(tris, dtype=np.int64)
    return nodes, tris, xs, ys


def setup_problem(nodes, tris):
    Nn = nodes.shape[0]
    Ne = tris.shape[0]
    xy = nodes
    x = xy[:, 0]
    y = xy[:, 1]
    # element coordinates
    xe = x[tris]
    ye = y[tris]
    x1, x2, x3 = xe[:, 0], xe[:, 1], xe[:, 2]
    y1, y2, y3 = ye[:, 0], ye[:, 1], ye[:, 2]
    area2 = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    if np.any(area2 <= 0):
        print("WARNING negative/zero areas:", np.sum(area2 <= 0), np.min(area2))
        # flip orientation if needed
        neg = area2 < 0
        if np.any(neg):
            tris[neg] = tris[neg][:, [0, 2, 1]]
            xe = x[tris]; ye = y[tris]
            x1, x2, x3 = xe[:, 0], xe[:, 1], xe[:, 2]
            y1, y2, y3 = ye[:, 0], ye[:, 1], ye[:, 2]
            area2 = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    area = 0.5 * area2
    dN1dx = (y2 - y3) / area2
    dN2dx = (y3 - y1) / area2
    dN3dx = (y1 - y2) / area2
    dN1dy = (x3 - x2) / area2
    dN2dy = (x1 - x3) / area2
    dN3dy = (x2 - x1) / area2
    B = np.zeros((Ne, 3, 6))
    B[:, 0, 0] = dN1dx; B[:, 0, 2] = dN2dx; B[:, 0, 4] = dN3dx
    B[:, 1, 1] = dN1dy; B[:, 1, 3] = dN2dy; B[:, 1, 5] = dN3dy
    B[:, 2, 0] = dN1dy; B[:, 2, 1] = dN1dx
    B[:, 2, 2] = dN2dy; B[:, 2, 3] = dN2dx
    B[:, 2, 4] = dN3dy; B[:, 2, 5] = dN3dx
    edofs = np.zeros((Ne, 6), dtype=np.int64)
    for a in range(3):
        edofs[:, 2*a] = 2*tris[:, a]
        edofs[:, 2*a+1] = 2*tris[:, a] + 1
    ndof = 2 * Nn

    # boundaries
    xmin = x.min(); xmax = x.max(); ymin = y.min(); ymax = y.max()
    tol = 1e-8
    fixed_dofs = []
    fixed_vals = {}
    # symmetry x=xmin: ux=0
    left = np.where(np.abs(x - xmin) < tol)[0]
    for n in left:
        fixed_dofs.append(2*n)
    # right x=xmax: ux=0 (roller)
    right = np.where(np.abs(x - xmax) < tol)[0]
    for n in right:
        fixed_dofs.append(2*n)
    # bottom y=ymin: ux=uy=0
    bot = np.where(np.abs(y - ymin) < tol)[0]
    for n in bot:
        fixed_dofs.append(2*n)
        fixed_dofs.append(2*n+1)
    # top footing nodes x<=HALF_B: uy prescribed (ux free)
    top = np.where(np.abs(y - ymax) < tol)[0]
    foot = np.array([n for n in top if x[n] <= HALF_B + 1e-7], dtype=int)
    foot = foot[np.argsort(x[foot])]
    footing_uy_dofs = 2*foot + 1
    for d in footing_uy_dofs:
        fixed_dofs.append(int(d))
    fixed_dofs = np.unique(np.array(fixed_dofs, dtype=int))

    # surcharge consistent nodal load on top edges with both nodes x>=HALF_B
    f_ext = np.zeros(ndof)
    top_sorted = top[np.argsort(x[top])]
    for a, b in zip(top_sorted[:-1], top_sorted[1:]):
        xa, xb = x[a], x[b]
        # edge entirely outside footing (starts at or right of edge)
        if xa >= HALF_B - 1e-7:
            l = xb - xa
            f_ext[2*a+1] += -Q_SUR * l / 2.0
            f_ext[2*b+1] += -Q_SUR * l / 2.0

    all_dofs = np.arange(ndof)
    free = np.setdiff1d(all_dofs, fixed_dofs)

    # sparse assembly index arrays
    row_idx = np.repeat(edofs, 6, axis=1).ravel()
    col_idx = np.tile(edofs, (1, 6)).ravel()

    data = dict(Nn=Nn, Ne=Ne, nodes=nodes, tris=tris, B=B, area=area,
                edofs=edofs, ndof=ndof, fixed_dofs=fixed_dofs, free=free,
                f_ext=f_ext, foot=foot, footing_uy_dofs=footing_uy_dofs,
                row_idx=row_idx, col_idx=col_idx, x=x, y=y)
    return data


def assemble(data, S4, D3=None):
    """S4: (Ne,4) stress [sxx,syy,szz,sxy]; D3: (Ne,3,3) tangent map or None."""
    B = data['B']; area = data['area']; edofs = data['edofs']
    Ne = data['Ne']
    ndof = data['ndof']
    S3 = S4[:, [0, 1, 3]]
    # internal force
    fe = area[:, None] * np.einsum('nji,nj->ni', B, S3)
    fint = np.zeros(ndof)
    np.add.at(fint, edofs.ravel(), fe.ravel())
    if D3 is None:
        return fint, None
    # tangent
    BT = B.transpose(0, 2, 1)  # (Ne,6,3)
    Ke = area[:, None, None] * np.einsum('nia,nab,nbk->nik', BT, D3, B)
    vals = Ke.ravel()
    K = sp.coo_matrix((vals, (data['row_idx'], data['col_idx'])),
                      shape=(ndof, ndof)).tocsr()
    return fint, K


def compute_stress_tangent(data, u, sigma_prev, eps_prev, delta=1e-6, need_tangent=True):
    B = data['B']; area = data['area']; edofs = data['edofs']
    Ne = data['Ne']
    ue = u[edofs]  # (Ne,6)
    eps = np.einsum('nij,nj->ni', B, ue)  # (Ne,3)
    deps = eps - eps_prev
    sig_tr = sigma_prev + deps @ C4x3.T
    sig_new, plast = return_map(sig_tr)
    if not need_tangent:
        return sig_new, eps, plast, None
    # Elastic tangent for all
    D3 = np.broadcast_to(C4x3[[0, 1, 3], :].T, (Ne, 3, 3)).copy() if False else None
    # Build elastic D3 (Ne,3,3): map eps3 -> [sxx,syy,sxy]
    Del = C4x3[[0, 1, 3], :]  # (3,3)
    D3 = np.broadcast_to(Del, (Ne, 3, 3)).copy()
    if np.any(plast):
        pidx = np.where(plast)[0]
        tr_p = sig_tr[pidx]  # (np,4)
        base = sig_new[pidx]  # (np,4)
        # perturb total strain component k; trial stress changes by C4x3[:,k]*delta
        for k in range(3):
            col = C4x3[:, k] * delta
            pert_tr = tr_p + col[None, :]
            pert_sig, _ = return_map(pert_tr)
            d4 = (pert_sig - base) / delta
            D3[pidx, :, k] = d4[:, [0, 1, 3]]
        # symmetrise in-plane tangent (associated plasticity -> symmetric)
        D3 = 0.5 * (D3 + D3.transpose(0, 2, 1))
    return sig_new, eps, plast, D3


def solve_step(data, u0, sigma_prev, eps_prev, d_total,
               max_iter=40, verbose=True, tol=1e-5):
    """Solve equilibrium for specified footing displacement d_total."""
    u = u0.copy()
    fixed = data['fixed_dofs']
    free = data['free']
    # set prescribed footing vertical displacement (others prescribed 0)
    # first zero all prescribed (fixed values are 0 except footing uy)
    u[fixed] = 0.0
    foot_uy = data['footing_uy_dofs']
    u[foot_uy] = -d_total
    f_ext = data['f_ext']
    # Newton
    for it in range(max_iter):
        # sigma_prev, eps_prev are state at start of this step
        sig, eps, plast, D3 = compute_stress_tangent(
            data, u, sigma_prev, eps_prev, need_tangent=True)
        fint, K = assemble(data, sig, D3)
        R = fint - f_ext
        Rf = R[free]
        rnorm = np.linalg.norm(Rf)
        # reaction at footing nodes (all footing uy dofs)
        reaction_vec = -R
        # sum footing reactions only vertical (includes subtracting f_ext)
        P = np.sum(reaction_vec[foot_uy])
        if verbose:
            print(f"    it {it:2d} |Rf|={rnorm:.4e}  P={P:.4f} kN/m  pl={np.sum(plast)}")
        if rnorm < tol:
            return u, sig, eps, plast, P, it+1, True
        Kff = K[free][:, free]
        try:
            du_f = spla.spsolve(Kff.tocsc(), -Rf)
        except Exception as e:
            print("solve failed", e)
            return u, sig, eps, plast, P, it+1, False
        if not np.all(np.isfinite(du_f)):
            print("non-finite solve")
            return u, sig, eps, plast, P, it+1, False
        # Damped line search on residual norm
        alpha = 1.0
        accepted = False
        rtry_best = np.inf
        alpha_best = 1.0
        u_try_best = None
        for ls in range(8):
            u_try = u.copy()
            u_try[free] += alpha * du_f
            sig_t, eps_t, pl_t, _ = compute_stress_tangent(
                data, u_try, sigma_prev, eps_prev, need_tangent=False)
            fint_t, _ = assemble(data, sig_t, None)
            R_t = fint_t - f_ext
            rt = np.linalg.norm(R_t[free])
            if rt < rtry_best:
                rtry_best = rt; alpha_best = alpha; u_try_best = u_try
            if rt <= max(tol, rnorm * (1.0 - 1e-4 * alpha)):
                accepted = True
                u = u_try
                break
            alpha *= 0.5
        if not accepted:
            # take best residual trial; if reset helps, continue
            u = u_try_best
            if alpha_best < 1.0 and verbose:
                print(f"      line search: best alpha={alpha_best} r={rtry_best:.4e}")
    if verbose:
        print(f"    NOT CONVERGED after {max_iter} iterations")
    return u, sig, eps, plast, P, max_iter, False


if __name__ == '__main__':
    t0 = time.time()
    # quick coarse test mesh
    L, H = 10.0, 8.0
    n1, d0x, n2, ny, d0y = int(sys.argv[1]) if len(sys.argv) > 1 else 16, 0.06, 24, 28, 0.06
    nodes, tris, xs, ys = build_mesh(L=L, H=H, n1=n1, d0x=d0x, n2=n2, ny=ny, d0y=d0y)
    data = setup_problem(nodes, tris)
    print(f"mesh: {data['Nn']} nodes, {data['Ne']} elements, {data['ndof']} dofs, "
          f"free {len(data['free'])}, foot nodes {len(data['foot'])}")
    print("build time", time.time()-t0)
    # initial state
    sigma_prev = np.zeros((data['Ne'], 4))
    eps_prev = np.zeros((data['Ne'], 3))
    u0 = np.zeros(data['ndof'])
    # Stage 1: surcharge with footing fixed at d=0
    print("Stage 1 surcharge")
    u, sig, eps, plast, P0, nit, ok = solve_step(data, u0, sigma_prev, eps_prev, 0.0)
    print(f"surcharge done ok={ok} nit={nit} P0={P0:.4f} time={time.time()-t0:.1f}")
    sigma_prev, eps_prev, u_prev = sig.copy(), eps.copy(), u.copy()
    # Stage 2: push with displacement increments
    # sequence
    ds = []
    # test: a handful of increments
    for d in np.arange(0.002, 0.0501, 0.002):
        ds.append(round(float(d), 6))
    for d in np.arange(0.055, 0.1501, 0.005):
        ds.append(round(float(d), 6))
    for d in np.arange(0.16, 0.3001, 0.01):
        ds.append(round(float(d), 6))
    results = []
    tstage = time.time()
    for d in ds:
        u, sig, eps, plast, P, nit, ok = solve_step(
            data, u_prev, sigma_prev, eps_prev, d, max_iter=30, verbose=False)
        results.append((d, P, nit, ok, int(np.sum(plast))))
        print(f"d={d:.4f} P={P:.4f} kPa  nit={nit:2d} ok={ok} pl={np.sum(plast)}"
              f"  elapsed={time.time()-tstage:.1f}s")
        if ok:
            u_prev, sigma_prev, eps_prev = u.copy(), sig.copy(), eps.copy()
        else:
            print("  STEP FAILED, stopping")
            break
        # stop if plateau over last several? later
    np.savez(os.path.join(os.path.dirname(__file__), 'quick_results.npz'),
             ds=[r[0] for r in results], Ps=[r[1] for r in results],
             nit=[r[2] for r in results], ok=[r[3] for r in results],
             pl=[r[4] for r in results])
    print("total time", time.time()-t0)
