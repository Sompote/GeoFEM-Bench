"""Plane-strain elastoplastic FE for a rough rigid strip footing on Tresca clay
under constant horizontal load and increasing vertical load.
Custom Q8 (serendipity) mesh, selective reduced integration for volumetric part,
associated Tresca plasticity (radial return), consistent algorithmic tangent.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
import time, json, sys

# ---------------- Material ----------------
CU = 50.0          # kPa
E = 15000.0        # kPa
NU = 0.49
G = E / (2.0 * (1.0 + NU))
KP = G / (1.0 - 2.0 * NU)   # p = KP * (ex+ey), p=(sx+sy)/2
B_FOOT = 2.0       # footing width m
H_LOAD = 50.0      # kN/m
V_SMALL = 10.0     # kN/m small preload
THICK = 1.0

# ---------------- Shape functions (Q8) ----------------
def q8_N(xi, eta):
    xi = np.asarray(xi)
    eta = np.asarray(eta)
    N = np.empty(xi.shape + (8,), dtype=np.result_type(xi, eta))
    N[..., 0] = -0.25 * (1 - xi) * (1 - eta) * (1 + xi + eta)
    N[..., 1] = -0.25 * (1 + xi) * (1 - eta) * (1 - xi + eta)
    N[..., 2] = -0.25 * (1 + xi) * (1 + eta) * (1 - xi - eta)
    N[..., 3] = -0.25 * (1 - xi) * (1 + eta) * (1 + xi - eta)
    N[..., 4] = 0.5 * (1 - xi**2) * (1 - eta)
    N[..., 5] = 0.5 * (1 + xi) * (1 - eta**2)
    N[..., 6] = 0.5 * (1 - xi**2) * (1 + eta)
    N[..., 7] = 0.5 * (1 - xi) * (1 - eta**2)
    return N

def q8_N_deriv(xi, eta):
    # complex-step exact derivative for polynomials
    h = 1e-10
    dN_dxi = np.imag(q8_N(xi + 1j * h, eta)) / h
    dN_deta = np.imag(q8_N(xi, eta + 1j * h)) / h
    return dN_dxi, dN_deta

def gauss_1d(points, weights):
    pts = []
    wts = []
    for p, w in zip(points, weights):
        pts.append(p)
        wts.append(w)
    return pts, wts

# 3x3 Gauss
gp3 = np.sqrt(3.0 / 5.0)
pts3 = [-gp3, 0.0, gp3]
wts3 = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0]
G3 = [(xi, eta, wx * wy) for xi, wx in zip(pts3, wts3)
      for eta, wy in zip(pts3, wts3)]
# 2x2 Gauss
gp2 = 1.0 / np.sqrt(3.0)
pts2 = [-gp2, gp2]
wts2 = [1.0, 1.0]
G2 = [(xi, eta, wx * wy) for xi, wx in zip(pts2, wts2)
      for eta, wy in zip(pts2, wts2)]

# Precompute reference shape derivatives at Gauss points
N3_ref = []
dN3_dxi_ref = []
dN3_deta_ref = []
for xi, eta, w in G3:
    N3_ref.append(q8_N(xi, eta))
    dx, dy = q8_N_deriv(xi, eta)
    dN3_dxi_ref.append(dx)
    dN3_deta_ref.append(dy)
N3_ref = np.array(N3_ref)            # (9,8)
dN3_dxi_ref = np.array(dN3_dxi_ref)  # (9,8)
dN3_deta_ref = np.array(dN3_deta_ref)
w3_ref = np.array([w for xi, eta, w in G3])

N2_ref = []
dN2_dxi_ref = []
dN2_deta_ref = []
for xi, eta, w in G2:
    N2_ref.append(q8_N(xi, eta))
    dx, dy = q8_N_deriv(xi, eta)
    dN2_dxi_ref.append(dx)
    dN2_deta_ref.append(dy)
N2_ref = np.array(N2_ref)
dN2_dxi_ref = np.array(dN2_dxi_ref)
dN2_deta_ref = np.array(dN2_deta_ref)
w2_ref = np.array([w for xi, eta, w in G2])


# 1-point (center) quadrature for volumetric part (sum weights = 4)
G1 = [(0.0, 0.0, 4.0)]


def build_mesh(L=10.0, D=10.0, n_in=10, n_side=16, p_side=1.4,
               ny=28, p_y=1.4, vol_gauss='2x2'):
    # corner x coords: [-L,...,-1] + [-1,...,1] + [1,...,L]
    s_vals = D * 0.0 + (L - B_FOOT / 2.0) * (np.arange(n_side + 1) / n_side) ** p_side
    # left: from -1-s (s reversed so ascending)
    x_left = (-B_FOOT / 2.0 - s_vals[::-1])[:-1]
    x_mid = np.linspace(-B_FOOT / 2.0, B_FOOT / 2.0, n_in + 1)
    x_right = (B_FOOT / 2.0 + s_vals)[1:]
    x_corner = np.concatenate([x_left, x_mid, x_right])
    nx = len(x_corner) - 1

    # y corner ascending from -D to 0. distance below surface d in [0,D]
    d_vals = D * (np.arange(ny + 1) / ny) ** p_y
    y_corner = (-d_vals[::-1])  # ascending -D ... 0
    # d_vals[0]=0 -> y=0 at end; d_vals[-1]=D -> y=-D first

    nxc = nx + 1
    nyc = ny + 1
    n_corner = nxc * nyc
    n_hmid = nx * nyc
    n_vmid = nxc * ny

    def cid(i, j):
        return j * nxc + i
    def hid(i, j):
        return n_corner + j * nx + i
    def vid(i, j):
        return n_corner + n_hmid + j * nxc + i

    Nnodes = n_corner + n_hmid + n_vmid
    coords = np.zeros((Nnodes, 2))

    ii, jj = np.meshgrid(np.arange(nxc), np.arange(nyc))
    coords[jj * nxc + ii, 0] = x_corner[ii]
    coords[jj * nxc + ii, 1] = y_corner[jj]

    ii, jj = np.meshgrid(np.arange(nx), np.arange(nyc))
    coords[n_corner + jj * nx + ii, 0] = 0.5 * (x_corner[ii] + x_corner[ii + 1])
    coords[n_corner + jj * nx + ii, 1] = y_corner[jj]

    ii, jj = np.meshgrid(np.arange(nxc), np.arange(ny))
    coords[n_corner + n_hmid + jj * nxc + ii, 0] = x_corner[ii]
    coords[n_corner + n_hmid + jj * nxc + ii, 1] = 0.5 * (y_corner[jj] + y_corner[jj + 1])

    ex_g, ey_g = np.meshgrid(np.arange(nx), np.arange(ny))
    ex = ex_g.ravel()
    ey = ey_g.ravel()
    nelem = len(ex)
    conn = np.empty((nelem, 8), dtype=np.int64)
    conn[:, 0] = cid(ex, ey)
    conn[:, 1] = cid(ex + 1, ey)
    conn[:, 2] = cid(ex + 1, ey + 1)
    conn[:, 3] = cid(ex, ey + 1)
    conn[:, 4] = hid(ex, ey)
    conn[:, 5] = vid(ex + 1, ey)
    conn[:, 6] = hid(ex, ey + 1)
    conn[:, 7] = vid(ex, ey)

    # element sizes
    wx = x_corner[ex + 1] - x_corner[ex]
    wy = y_corner[ey + 1] - y_corner[ey]
    detJ = wx * wy / 4.0

    # B matrices
    # B_d: (nelem,9,2,16), strain [e=ex-ey, gamma=du/dy+dv/dx]
    # B_v: (nelem,4,16), strain ev=ex+ey
    B_d = np.zeros((nelem, 9, 2, 16))
    for g in range(9):
        dNdx = dN3_dxi_ref[g][None, :] * (2.0 / wx)[:, None]
        dNdy = dN3_deta_ref[g][None, :] * (2.0 / wy)[:, None]
        B_d[:, g, 0, 0::2] = dNdx
        B_d[:, g, 0, 1::2] = -dNdy
        B_d[:, g, 1, 0::2] = dNdy
        B_d[:, g, 1, 1::2] = dNdx
    if vol_gauss == '2x2':
        Gv = G2
    elif vol_gauss == '1':
        Gv = G1
    elif vol_gauss == '3x3':
        Gv = G3
    else:
        raise ValueError(vol_gauss)
    ngv = len(Gv)
    Nv_ref = []
    dNv_dxi_ref = []
    dNv_deta_ref = []
    for xi, eta, w in Gv:
        Nv_ref.append(q8_N(xi, eta))
        dx, dy = q8_N_deriv(xi, eta)
        dNv_dxi_ref.append(dx)
        dNv_deta_ref.append(dy)
    Nv_ref = np.array(Nv_ref)
    dNv_dxi_ref = np.array(dNv_dxi_ref)
    dNv_deta_ref = np.array(dNv_deta_ref)
    wv_ref = np.array([w for xi, eta, w in Gv])

    B_v = np.zeros((nelem, ngv, 16))
    for g in range(ngv):
        dNdx = dNv_dxi_ref[g][None, :] * (2.0 / wx)[:, None]
        dNdy = dNv_deta_ref[g][None, :] * (2.0 / wy)[:, None]
        B_v[:, g, 0::2] = dNdx
        B_v[:, g, 1::2] = dNdy

    wdet3 = detJ[:, None] * w3_ref[None, :] * THICK
    wdet2 = detJ[:, None] * wv_ref[None, :] * THICK

    # renumber nodes in layered (y, x) order to minimise matrix bandwidth
    order = np.lexsort((coords[:, 0], coords[:, 1]))
    inv = np.empty(Nnodes, dtype=np.int64)
    inv[order] = np.arange(Nnodes)
    coords = coords[order]
    conn = inv[conn]

    return dict(coords=coords, conn=conn, nelem=nelem, Nnodes=Nnodes,
                B_d=B_d, B_v=B_v, wdet3=wdet3, wdet2=wdet2,
                x_corner=x_corner, y_corner=y_corner, L=L, D=D,
                nx=nx, ny=ny)


def setup_model(mesh, rough=True):
    coords = mesh['coords']
    conn = mesh['conn']
    Nnodes = mesh['Nnodes']
    L = mesh['L']
    D = mesh['D']

    # footing nodes: top surface y=0 within [-B/2,B/2]
    tol = 1e-8
    foot_mask = (np.abs(coords[:, 1]) < tol) & \
                (coords[:, 0] >= -B_FOOT / 2.0 - tol) & \
                (coords[:, 0] <= B_FOOT / 2.0 + tol)
    foot_nodes = np.where(foot_mask)[0]
    is_foot = np.zeros(Nnodes, dtype=bool)
    is_foot[foot_nodes] = True
    nonfoot = np.where(~is_foot)[0]

    full_to_red = -np.ones(2 * Nnodes + 2, dtype=np.int64)
    if rough:
        full_to_red[2 * nonfoot] = 2 * np.arange(len(nonfoot))
        full_to_red[2 * nonfoot + 1] = 2 * np.arange(len(nonfoot)) + 1
        master_x = 2 * len(nonfoot)
        master_y = master_x + 1
        n_red = master_x + 2
        full_to_red[2 * foot_nodes] = master_x
        full_to_red[2 * foot_nodes + 1] = master_y
    else:
        nf = len(nonfoot)
        full_to_red[2 * nonfoot] = 2 * np.arange(nf)
        full_to_red[2 * nonfoot + 1] = 2 * np.arange(nf) + 1
        base = 2 * nf
        foot_ux = base + np.arange(len(foot_nodes))
        full_to_red[2 * foot_nodes] = foot_ux
        master_x = int(foot_ux[0])
        master_y = base + len(foot_nodes)
        full_to_red[2 * foot_nodes + 1] = master_y
        n_red = master_y + 1

    conn_full = np.empty((mesh['nelem'], 16), dtype=np.int64)
    conn_full[:, 0::2] = 2 * conn
    conn_full[:, 1::2] = 2 * conn + 1
    conn_red = full_to_red[conn_full]

    # structural fixed dofs (bottom ux=uy=0, sides ux=0)
    fixed_mask = np.zeros(n_red, dtype=bool)
    fixed_bottom = coords[:, 1] <= -D + tol
    fixed_side = (coords[:, 0] <= -L + tol) | (coords[:, 0] >= L - tol)
    for node in np.where(fixed_bottom)[0]:
        fixed_mask[full_to_red[2 * node]] = True
        fixed_mask[full_to_red[2 * node + 1]] = True
    for node in np.where(fixed_side)[0]:
        fixed_mask[full_to_red[2 * node]] = True

    # precompute sparse assembly row/col indices
    nelem = mesh['nelem']
    rows = np.broadcast_to(conn_red[:, :, None], (nelem, 16, 16)).ravel().copy()
    cols = np.broadcast_to(conn_red[:, None, :], (nelem, 16, 16)).ravel().copy()

    return dict(foot_nodes=foot_nodes, full_to_red=full_to_red,
                master_x=master_x, master_y=master_y, n_red=n_red,
                conn_red=conn_red, fixed_mask=fixed_mask,
                rows=rows, cols=cols)


class Solver:
    def __init__(self, mesh, model):
        self.mesh = mesh
        self.model = model
        nelem = mesh['nelem']
        self.B_d = mesh['B_d']
        self.B_v = mesh['B_v']
        self.wdet3 = mesh['wdet3']
        self.wdet2 = mesh['wdet2']
        self.conn_red = model['conn_red']
        self.n_red = model['n_red']
        self.rows = model['rows']
        self.cols = model['cols']
        self.master_x = model['master_x']
        self.master_y = model['master_y']
        self.fixed_mask = model['fixed_mask'].copy()
        # state at previous converged step
        self.z_old = np.zeros((nelem, 9, 2))
        self.ed_old = np.zeros((nelem, 9, 2))
        self.u = np.zeros(self.n_red)
        self.F_ext = np.zeros(self.n_red)
        # for progress
        self.it_total = 0

    def eval(self, u_red, need_tangent=True):
        u_e = u_red[self.conn_red]  # (nelem,16)
        ed = np.einsum('egai,ei->ega', self.B_d, u_e, optimize=True)
        ev = np.einsum('egi,ei->eg', self.B_v, u_e, optimize=True)

        ded = ed - self.ed_old
        z_tr = self.z_old + G * ded
        q_tr = np.sqrt(z_tr[..., 0]**2 + z_tr[..., 1]**2)
        q_safe = np.maximum(q_tr, 1e-14)
        plastic = q_tr > CU
        scale = np.where(plastic, CU / q_safe, 1.0)
        z_new = z_tr * scale[..., None]

        # internal force
        f_dev = np.einsum('egai,ega->ei', self.B_d, z_new * self.wdet3[..., None], optimize=True)
        p = KP * ev
        f_p = np.einsum('egi,eg->ei', self.B_v, p * self.wdet2, optimize=True)
        fe = f_dev + f_p
        f_int = np.bincount(self.conn_red.ravel(), weights=fe.ravel(),
                            minlength=self.n_red)

        if not need_tangent:
            return f_int, z_new, ed

        # algorithmic tangent for deviatoric part
        # elastic: G I; plastic: G*cu/q * (I - n n^T)
        n_s = z_tr[..., 0] / q_safe
        n_t = z_tr[..., 1] / q_safe
        fac = np.where(plastic, G * CU / q_safe, G)
        A = np.empty_like(z_tr)[..., :, :]  # shape (nelem,9,2,2)
        # fill manually to avoid mistakes
        A00 = np.where(plastic,
                       fac * (1.0 - n_s * n_s),
                       G)
        A11 = np.where(plastic,
                       fac * (1.0 - n_t * n_t),
                       G)
        A01 = np.where(plastic,
                       -fac * n_s * n_t,
                       0.0)
        A = np.stack([np.stack([A00, A01], axis=-1),
                      np.stack([A01, A11], axis=-1)], axis=-2)
        Aw = A * self.wdet3[..., None, None]
        Ke_dev = np.einsum('egai,egab,egbj->eij', self.B_d, Aw, self.B_d,
                           optimize=True)
        Ke_p = np.einsum('egi,eg,egj->eij', self.B_v,
                         KP * self.wdet2, self.B_v, optimize=True)
        Ke = Ke_dev + Ke_p
        K = coo_matrix((Ke.ravel(), (self.rows, self.cols)),
                       shape=(self.n_red, self.n_red)).tocsr()
        return f_int, K, z_new, ed

    def newton(self, free_mask, prescribed=None, maxit=30, tol=1e-6,
               verbose=False, line_search=True):
        """Solve equilibrium on free_mask using Newton.
        prescribed: dict red_dof -> value (kept fixed).
        Returns (converged bool, f_int, n_iter).
        """
        if prescribed is None:
            prescribed = {}
        for d, val in prescribed.items():
            self.u[d] = val
        free_idx = np.where(free_mask)[0]
        f_int = None
        for it in range(maxit):
            res = self.eval(self.u, need_tangent=True)
            f_int, K, z_new, ed = res
            R = f_int - self.F_ext
            norm_r = np.linalg.norm(R[free_idx])
            if verbose:
                print(f'    it {it}: |R|={norm_r:.4e}')
            if norm_r < tol * max(1.0, np.linalg.norm(self.F_ext)) or \
               (it > 0 and norm_r < tol * 1.0):
                self.z_old = z_new
                self.ed_old = ed
                self.it_total += it + 1
                return True, f_int, it + 1
            Kff = K[free_idx][:, free_idx]
            rhs = -R[free_idx]
            try:
                du = spsolve(Kff.tocsc(), rhs)
            except Exception as e:
                if verbose:
                    print('   spsolve failed', e)
                return False, f_int, it + 1
            if not np.all(np.isfinite(du)):
                return False, f_int, it + 1
            if np.max(np.abs(du)) > 0.1:
                du *= 0.5
            if line_search:
                alpha = 1.0
                accepted = False
                best_norm = np.inf
                best_u = None
                for ls in range(8):
                    u_try = self.u.copy()
                    u_try[free_idx] += alpha * du
                    f_try, _, _ = self.eval(u_try, need_tangent=False)
                    R_try = f_try - self.F_ext
                    ntrial = np.linalg.norm(R_try[free_idx])
                    if np.isfinite(ntrial) and ntrial < best_norm:
                        best_norm = ntrial
                        best_u = u_try
                    if np.isfinite(ntrial) and ntrial < (1.0 - 1e-4 * alpha) * norm_r:
                        self.u = u_try
                        accepted = True
                        break
                    alpha *= 0.5
                if not accepted:
                    if best_u is not None and best_norm < norm_r:
                        self.u = best_u
                    else:
                        # take small step in Newton direction
                        self.u[free_idx] += 0.1 * du
            else:
                self.u[free_idx] += du
            if verbose:
                print(f'      |du|max={np.max(np.abs(du)):.3e}')
            if np.max(np.abs(du)) < 1e-10 and norm_r < tol * 100:
                self.z_old = z_new
                self.ed_old = ed
                self.it_total += it + 1
                return True, f_int, it + 1
        return False, f_int, maxit


def run_analysis(L=10.0, D=10.0, n_in=10, n_side=16, ny=28,
                 dy_step=0.002, uy_max=-0.12, h_steps=10,
                 tol=1e-6, verbose=True, rough=True, vol_gauss='2x2',
                 p_side=1.4, p_y=1.4, max_step=0.02):
    t0 = time.time()
    mesh = build_mesh(L=L, D=D, n_in=n_in, n_side=n_side, ny=ny,
                      vol_gauss=vol_gauss, p_side=p_side, p_y=p_y)
    model = setup_model(mesh, rough=rough)
    solver = Solver(mesh, model)
    mx = model['master_x']
    my = model['master_y']
    fixed = solver.fixed_mask.copy()
    # make sure master y/x not structurally fixed
    fixed[mx] = False
    fixed[my] = False

    print(f'Mesh: {mesh["nelem"]} elements, {mesh["Nnodes"]} nodes, '
          f'{model["n_red"]} reduced dofs, footing nodes={len(model["foot_nodes"])}')

    # ---- Stage 1: small vertical load + ramp horizontal load to 50 ----
    # both masters force-controlled (free)
    free1 = ~fixed
    solver.F_ext[:] = 0.0
    solver.F_ext[my] = -V_SMALL
    solver.F_ext[mx] = 0.0
    ok, f_int, nit = solver.newton(free1, verbose=False, tol=tol)
    print('Stage1 V only converged:', ok, 'time', time.time() - t0)
    if ok:
        print('  V reaction =', -f_int[my], ' Ux=', solver.u[mx], ' Uy=', solver.u[my])

    for k in range(1, h_steps + 1):
        Hcur = H_LOAD * k / h_steps
        solver.F_ext[mx] = Hcur
        ok, f_int, nit = solver.newton(free1, verbose=False, tol=tol)
        print(f'Stage1 H={Hcur:6.2f}: conv={ok}, it_tot={solver.it_total}, '
              f'Ux={solver.u[mx]:.5f}, Uy={solver.u[my]:.5f}, '
              f'Vreact={-f_int[my]:.3f}')
        if not ok:
            # try substepping this H increment
            print('  Newton failed; trying substeps')
            Hprev = H_LOAD * (k - 1) / h_steps
            nsub = 4
            for j in range(1, nsub + 1):
                Hcur2 = Hprev + (Hcur - Hprev) * j / nsub
                solver.F_ext[mx] = Hcur2
                ok2, f_int, nit2 = solver.newton(free1, verbose=False, tol=tol)
                print(f'    sub H={Hcur2:6.2f}: conv={ok2}, Ux={solver.u[mx]:.5f}')
                if not ok2:
                    print('    substep failed too'); sys.exit(1)

    V_start = -f_int[my]
    Uy_start = solver.u[my]
    print(f'End stage 1: H=50, V={V_start:.3f}, Uy={Uy_start:.6f}, Ux={solver.u[mx]:.6f}')

    # ---- Stage 2: vertical displacement control, H held constant ----
    solver.F_ext[my] = 0.0
    solver.F_ext[mx] = H_LOAD
    free2 = (~fixed) & (np.arange(model['n_red']) != my)
    # enforce current uy
    prescribed = {my: Uy_start}

    # record initial point
    records = [(0, Uy_start, V_start, solver.u[mx], 0.0)]
    step = 0
    dstep = dy_step
    min_step = 1e-4
    uy_final = Uy_start + uy_max
    while solver.u[my] > uy_final + 1e-12:
        u_prev = solver.u.copy()
        target = max(u_prev[my] - dstep, uy_final)
        ok = False
        for attempt in range(10):
            solver.u = u_prev.copy()
            solver.u[my] = target
            ok, f_int, nit = solver.newton(free2, prescribed={my: target},
                                           tol=tol, verbose=False)
            if ok:
                break
            dstep *= 0.5
            if dstep < min_step:
                break
            target = max(u_prev[my] - dstep, uy_final)
            if verbose:
                print(f'  step failed, reducing dstep to {dstep:.5f}')
        if not ok:
            print('Could not converge; stopping'); break
        step += 1
        V = -f_int[my]
        Hreact = f_int[mx]
        records.append((step, solver.u[my], V, solver.u[mx], Hreact))
        if verbose:
            print(f'step {step:4d}: Uy={solver.u[my]: .5f}, V={V:8.3f}, '
                  f'Ux={solver.u[mx]: .5f}, Hreact={Hreact:7.3f}, '
                  f'it={solver.it_total}, nit={nit}, t={time.time()-t0:5.1f}s')
        # adapt step based on iterations needed
        if nit <= 12:
            dstep = min(dstep * 1.3, max_step)
        elif nit >= 15:
            dstep = max(dstep * 0.7, min_step)
        if step > 2000:
            break
    Vmax = max(r[2] for r in records)
    print(f'Done. Max V={Vmax:.3f} kN/m at Uy={records[int(np.argmax([r[2] for r in records]))][1]:.5f}. '
          f'Total time {time.time()-t0:.1f}s, newton its={solver.it_total}')
    return mesh, model, solver, records


if __name__ == '__main__':
    mesh, model, solver, records = run_analysis(
        L=10.0, D=10.0, n_in=10, n_side=16, ny=28,
        dy_step=0.002, uy_max=-0.12, h_steps=10, tol=1e-6)
    np.savez('fe_results.npz', records=np.array(records),
             coords=mesh['coords'], conn=mesh['conn'],
             u=solver.u)
