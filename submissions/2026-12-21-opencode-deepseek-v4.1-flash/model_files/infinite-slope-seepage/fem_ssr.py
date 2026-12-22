#!/usr/bin/env python3
"""
Infinite slope with slope-parallel seepage, strength-reduction FE analysis.

Plane-strain Q4 finite element model in slope-aligned coordinates (s along
slope downslope, n normal to slope upward from bedrock).  The slope is
represented by a repetitive slice with periodic boundary conditions in s.
Steady seepage is solved with a scalar Q4 FE Laplace problem, and the
effective-stress elastoplastic FE problem with Mohr-Coulomb (dilatancy 0)
is solved by Newton iteration and strength reduction (c and tan(phi) divided
by F).

Outputs: results used for report.md and answer.json.
"""
import json
import os
import numpy as np
from scipy.linalg import solve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------- problem data --------------------------------
BETA = np.deg2rad(20.0)
H = 3.0                    # vertical soil thickness (m)
GAM_SAT = 20.0             # kN/m3
GAM_W = 9.81               # kN/m3
GAM_P = GAM_SAT - GAM_W
C0 = 10.0                  # kPa
PHI0 = np.deg2rad(32.0)
E0 = 20000.0               # kPa
NU0 = 0.3

HBAR = H * np.cos(BETA)    # normal thickness to bedrock (m)

# analytic infinite-slope solution
_sig_n = GAM_P * H * np.cos(BETA) ** 2
_tau = GAM_SAT * H * np.sin(BETA) * np.cos(BETA)
FS_ANALYTIC = (C0 + _sig_n * np.tan(PHI0)) / _tau


def q4_data(nx, ny, Ls, h):
    """Build Q4 mesh data with periodic mapping in s. Returns dict of arrays."""
    dx = Ls / nx
    dy = h / ny
    n_unique = nx * (ny + 1)
    ndof = 2 * n_unique

    # shape functions on reference square
    gp = 1.0 / np.sqrt(3.0)
    gps = [(-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp)]
    # corner signs for Q4 nodes: (xi,eta)
    signs = [(-1, -1), (1, -1), (1, 1), (-1, 1)]

    B_list = []
    dV_list = []
    dof_list = []
    N_list = []
    elem_nodes_list = []
    for ey in range(ny):
        for ex in range(nx):
            # node ids (periodic in x): ix = ex or (ex+1) mod nx
            ix0 = ex
            ix1 = (ex + 1) % nx
            n0 = ey * nx + ix0
            n1 = ey * nx + ix1
            n2 = (ey + 1) * nx + ix1
            n3 = (ey + 1) * nx + ix0
            en = [n0, n1, n2, n3]
            elem_nodes_list.append(en)
            edofs = []
            for nid in en:
                edofs.extend([2 * nid, 2 * nid + 1])
            edofs = np.array(edofs, dtype=int)
            for (xi, eta) in gps:
                N = np.zeros(4)
                dNx = np.zeros(4)
                dNy = np.zeros(4)
                for i, (sx, sy) in enumerate(signs):
                    N[i] = 0.25 * (1 + sx * xi) * (1 + sy * eta)
                    dN_dxi = 0.25 * sx * (1 + sy * eta)
                    dN_deta = 0.25 * sy * (1 + sx * xi)
                    dNx[i] = dN_dxi * 2.0 / dx
                    dNy[i] = dN_deta * 2.0 / dy
                B = np.zeros((3, 8))
                for i in range(4):
                    B[0, 2 * i] = dNx[i]
                    B[1, 2 * i + 1] = dNy[i]
                    B[2, 2 * i] = dNy[i]
                    B[2, 2 * i + 1] = dNx[i]
                B_list.append(B)
                dV_list.append(dx * dy / 4.0)  # weight 1 for 2x2 Gauss
                dof_list.append(edofs)
                N_list.append(N)
    return dict(nx=nx, ny=ny, Ls=Ls, h=h, dx=dx, dy=dy,
                n_unique=n_unique, ndof=ndof,
                B=np.array(B_list), dV=np.array(dV_list),
                dofs=np.array(dof_list), N=np.array(N_list),
                elem_nodes=np.array(elem_nodes_list),
                n_elem=nx * ny)


def assemble_scalar(mesh, k=1.0):
    """Scalar Q4 diffusion stiffness and load helpers."""
    # gradients of N: use B with only first two rows? build directly
    nG = mesh["B"].shape[0]
    grad = np.zeros((nG, 2, 4))
    # recover dNx,dNy from B: B[0,2i]=dNx_i, B[1,2i+1]=dNy_i
    for i in range(4):
        grad[:, 0, i] = mesh["B"][:, 0, 2 * i]
        grad[:, 1, i] = mesh["B"][:, 1, 2 * i + 1]
    Ke_gp = np.einsum("gai,gaj->gij", grad, grad) * k * mesh["dV"][:, None, None]
    nd = mesh["n_unique"]
    K = np.zeros((nd, nd))
    # map scalar node dofs from mesh dofs (every 0th of each element pair)
    # build node ids from element dofs: 2*nid => nid
    node_dofs = (mesh["dofs"][:, ::2] // 2)
    rows = np.repeat(node_dofs[:, :, None], 4, axis=2).ravel()
    cols = np.repeat(node_dofs[:, None, :], 4, axis=1).ravel()
    vals = Ke_gp.ravel()
    np.add.at(K, (rows, cols), vals)
    return K, grad, node_dofs


def solve_seepage(mesh):
    """Solve steady seepage for phi = p/gamma_w + n*cos(beta), periodic in s.

    Laplace: div(k grad phi)=0, top phi = h*cos(beta) (p=0 at water table),
    base no-flow (zero gradient in n), periodic sides.
    """
    K, grad, node_dofs = assemble_scalar(mesh, k=1.0)
    nd = mesh["n_unique"]
    # node coords unique: id = iy*nx + ix
    nx, ny = mesh["nx"], mesh["ny"]
    ncoord = np.zeros((nd, 2))
    for iy in range(ny + 1):
        for ix in range(nx):
            ncoord[iy * nx + ix] = [ix * mesh["Ls"] / nx, iy * mesh["h"] / ny]
    top_nodes = [ny * nx + ix for ix in range(nx)]
    base_nodes = [0 * nx + ix for ix in range(nx)]
    phi_top = mesh["h"] * np.cos(BETA)
    fixed = np.zeros(nd, dtype=bool)
    fixed[top_nodes] = True
    free = ~fixed
    phi = np.zeros(nd)
    phi[top_nodes] = phi_top
    rhs = -K[np.ix_(free, fixed)] @ phi[fixed]
    phi[free] = solve(K[np.ix_(free, free)], rhs, assume_a="pos")
    # note: bottom no-flow is natural Neumann (zero flux) automatically
    p_head = phi - ncoord[:, 1] * np.cos(BETA)  # p/gamma_w
    p_nodal = GAM_W * p_head
    # nodal pressure gradient at GPs from scalar shape functions
    p_gp = np.sum(mesh["N"] * p_nodal[node_dofs], axis=1)
    # analytic pressure field
    p_exact = GAM_W * (mesh["h"] - np.repeat(
        np.repeat(np.arange(ny), 1), 0))  # placeholder not used
    return dict(phi=phi, p_nodal=p_nodal, K=K, ncoord=ncoord,
                p_head_exact=lambda n: (mesh["h"] - n) * np.cos(BETA))


def plane_strain_D(E, nu):
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    G = E / (2 * (1 + nu))
    C = np.array([[lam + 2 * G, lam, 0.0],
                  [lam, lam + 2 * G, 0.0],
                  [0.0, 0.0, G]])
    return C, lam, G


def stress_return(eps, ep_xx, ep_yy, ep_xy, C, G, c, phi):
    """Vectorized plane-strain Mohr-Coulomb return mapping (tension positive).

    eps: (nGP,3) [exx, eyy, gamma_xy] total strain, ep_* (nGP,) tensor plastic strain.
    Returns sigma (nGP,3), new ep_*, tangent D (nGP,3,3), yielded mask.
    Non-associated with dilatancy psi=0 (pure shear plastic flow).
    """
    exx = eps[:, 0] - ep_xx
    eyy = eps[:, 1] - ep_yy
    gxy = eps[:, 2] - 2.0 * ep_xy

    C11, C12 = C[0, 0], C[0, 1]
    sxx = C11 * exx + C12 * eyy
    syy = C12 * exx + C11 * eyy
    txy = G * gxy

    m = 0.5 * (sxx + syy)
    d = 0.5 * (sxx - syy)
    r = np.sqrt(d * d + txy * txy)
    sinp = np.sin(phi)
    cosp = np.cos(phi)
    f = 2.0 * r + 2.0 * m * sinp - 2.0 * c * cosp
    yld = f > 1e-12

    sigma = np.empty_like(eps)
    sigma[:, 0] = sxx
    sigma[:, 1] = syy
    sigma[:, 2] = txy

    D = np.empty((eps.shape[0], 3, 3))
    D[:] = C

    if np.any(yld):
        idx = np.where(yld)[0]
        mm = m[idx]
        rr = r[idx]
        dd = d[idx]
        tt = txy[idx]
        r_new = c * cosp - mm * sinp
        # guard against negative radius (should not occur under compression)
        r_new = np.maximum(r_new, 0.0)
        q = r_new / np.maximum(rr, 1e-30)
        sigma[idx, 0] = mm + q * dd
        sigma[idx, 1] = mm - q * dd
        sigma[idx, 2] = q * tt

        cos2 = dd / np.maximum(rr, 1e-30)
        sin2 = tt / np.maximum(rr, 1e-30)
        dl = f[idx] / (4.0 * G)

        # consistent tangent in global Voigt basis
        # m = 0.5*(sxx+syy), d=0.5*(sxx-syy), t=txy
        # derivative vectors w.r.t eps [exx,eyy,gxy]
        # dm = a*(dexx+deyy), a=(C11+C12)/2
        # dd = G*(dexx-deyy), dt = G*dgxy
        a = 0.5 * (C11 + C12)
        dm = np.array([a, a, 0.0])
        ddv = np.array([G, -G, 0.0])
        dtv = np.array([0.0, 0.0, G])
        for k, ii in enumerate(idx):
            ri = rr[k]
            c2 = cos2[k]
            s2 = sin2[k]
            rn = r_new[k]
            qk = q[k]
            ddi = dd[k]
            tti = tt[k]
            mmi = mm[k]
            # dr = c2*dd_df + s2*dt_df
            dr = c2 * ddv + s2 * dtv
            # dq = -(sinp/r) dm - (r_new/r^2) dr
            dq = -(sinp / ri) * dm - (rn / (ri * ri)) * dr
            dsxx = dm + qk * ddv + ddi * dq
            dsyy = dm - qk * ddv - ddi * dq
            dtxy = qk * dtv + tti * dq
            D[ii, 0, :] = dsxx
            D[ii, 1, :] = dsyy
            D[ii, 2, :] = dtxy

    # plastic strain increment
    ep_new_xx = ep_xx.copy()
    ep_new_yy = ep_yy.copy()
    ep_new_xy = ep_xy.copy()
    dl_all = np.zeros(eps.shape[0])
    if np.any(yld):
        idx = np.where(yld)[0]
        rr = r[idx]
        cos2 = d[idx] / np.maximum(rr, 1e-30)
        sin2 = txy[idx] / np.maximum(rr, 1e-30)
        dl = f[idx] / (4.0 * G)
        dl_all[idx] = dl
        ep_new_xx[idx] += dl * cos2
        ep_new_yy[idx] -= dl * cos2
        ep_new_xy[idx] += dl * sin2
    return sigma, ep_new_xx, ep_new_yy, ep_new_xy, D, yld, dl_all


class SlopeFE:
    def __init__(self, nx=4, ny=24, Ls=6.0):
        self.mesh = q4_data(nx, ny, Ls, HBAR)
        self.C, self.lam, self.G = plane_strain_D(E0, NU0)
        self.ndof = self.mesh["ndof"]
        self.nGP = self.mesh["B"].shape[0]
        self.mesh_dofs = self.mesh["dofs"]  # (nGP,8)
        # base fixed: node ids 0..nx-1
        nx_ = self.mesh["nx"]
        fixed = np.zeros(self.ndof, dtype=bool)
        for ix in range(nx_):
            fixed[2 * ix] = True
            fixed[2 * ix + 1] = True
        self.fixed = fixed
        self.free = ~fixed
        # body force effective: [gamma_sat sin beta, -gamma' cos beta]
        self.bvec = np.array([GAM_SAT * np.sin(BETA),
                              -GAM_P * np.cos(BETA)])
        self.f_ext = self.assemble_body_force()
        # plastic strain history per GP
        self.ep_xx = np.zeros(self.nGP)
        self.ep_yy = np.zeros(self.nGP)
        self.ep_xy = np.zeros(self.nGP)
        self.u = np.zeros(self.ndof)

    def assemble_body_force(self):
        N = self.mesh["N"]  # (nGP,4)
        dV = self.mesh["dV"]
        nd = self.ndof
        f = np.zeros(nd)
        for comp in range(2):
            fe = np.zeros((N.shape[0], 4))
            fe[:, :] = N * self.bvec[comp] * dV[:, None]
            dof = self.mesh["dofs"][:, comp::2]  # (nGP,4)
            np.add.at(f, dof.ravel(), fe.ravel())
        return f

    def strain_from_u(self, u):
        ue = u[self.mesh_dofs]  # (nGP,8)
        eps = np.einsum("gai,gi->ga", self.mesh["B"], ue)
        return eps

    def internal_and_tangent(self, u, c, phi):
        eps = self.strain_from_u(u)
        sig, epxx, epyy, epxy, D, yld, dl = stress_return(
            eps, self.ep_xx, self.ep_yy, self.ep_xy,
            self.C, self.G, c, phi)
        # internal force
        ce = np.einsum("gai,ga,g->gi", self.mesh["B"], sig, self.mesh["dV"])
        fint = np.zeros(self.ndof)
        np.add.at(fint, self.mesh_dofs.ravel(), ce.ravel())
        # tangent
        B = self.mesh["B"]
        Ke = np.einsum("gai,gab,gbj,g->gij", B, D, B, self.mesh["dV"])
        # scatter into dense matrix (ndof small)
        K = np.zeros((self.ndof, self.ndof))
        dofs = self.mesh_dofs
        rows = np.repeat(dofs[:, :, None], 8, axis=2)
        cols = np.repeat(dofs[:, None, :], 8, axis=1)
        np.add.at(K, (rows.ravel(), cols.ravel()), Ke.ravel())
        return fint, K, dict(sig=sig, ep_xx=epxx, ep_yy=epyy, ep_xy=epxy,
                             yld=yld, dl=dl)

    def solve_step(self, u0, load_prev, load_target, c, phi,
                   tol=1e-7, maxit=40, verbose=False):
        u = u0.copy()
        f_target = load_target * self.f_ext
        normf = max(np.linalg.norm(f_target[self.free]), 1.0)
        converged = False
        it = 0
        for it in range(1, maxit + 1):
            fint, K, state = self.internal_and_tangent(u, c, phi)
            res = f_target - fint
            rnorm = np.linalg.norm(res[self.free]) / normf
            if verbose:
                print(f"    it {it:2d} res {rnorm:.3e}")
            if rnorm < tol:
                converged = True
                break
            Kff = K[np.ix_(self.free, self.free)]
            try:
                du = solve(Kff, res[self.free], assume_a="gen")
            except Exception:
                try:
                    du = np.linalg.lstsq(Kff, res[self.free], rcond=None)[0]
                except Exception:
                    return False, u, state, it, rnorm
            if not np.all(np.isfinite(du)):
                return False, u, state, it, rnorm
            # damped Newton / line search on residual norm
            alpha = 1.0
            accepted = False
            for ls in range(12):
                utry = u.copy()
                utry[self.free] += alpha * du
                ftry, _, _ = self.internal_and_tangent(utry, c, phi)
                rtry = np.linalg.norm((f_target - ftry)[self.free]) / normf
                if np.isfinite(rtry) and (rtry < rnorm or rtry < tol):
                    u = utry
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                u[self.free] += alpha * du
        # final state at converged u
        fint, K, state = self.internal_and_tangent(u, c, phi)
        rnorm = np.linalg.norm((f_target - fint)[self.free]) / normf
        converged = rnorm < tol * 10
        return converged, u, state, it, rnorm

    def run_strength_reduction(self, F, nsteps=8, tol=1e-6, maxit=40,
                               npost=15, verbose=False):
        """Apply gravity in load steps with reduced c, tan(phi)."""
        c = C0 / F
        phi = np.arctan(np.tan(PHI0) / F)
        # reset state
        self.ep_xx[:] = 0.0
        self.ep_yy[:] = 0.0
        self.ep_xy[:] = 0.0
        u = np.zeros(self.ndof)
        load_prev = 0.0
        # load schedule: uniform inc then maybe smaller at end
        if npost > 0:
            sched = list(np.linspace(0, 0.8, max(2, nsteps)))
            sched += list(np.linspace(0.8, 1.0, npost)[1:])
        else:
            sched = list(np.linspace(0, 1.0, nsteps + 1))
        max_disp = 0.0
        for li, lt in enumerate(sched[1:], start=1):
            ok, u, state, it, rnorm = self.solve_step(
                u, load_prev, lt, c, phi, tol=tol, maxit=maxit,
                verbose=verbose)
            if verbose:
                print(f"  step {li} load {lt:.3f} ok={ok} it={it} r={rnorm:.2e} "
                      f"umax={np.max(np.abs(u)):.4g}")
            if not ok:
                return dict(converged=False, F=F, u=u, load=lt,
                            step=li, reason="step_failed", umax=np.max(np.abs(u)))
            # commit plastic strains
            self.ep_xx = state["ep_xx"].copy()
            self.ep_yy = state["ep_yy"].copy()
            self.ep_xy = state["ep_xy"].copy()
            load_prev = lt
            max_disp = np.max(np.abs(u))
        # commit final
        self.u = u.copy()
        return dict(converged=True, F=F, u=u, load=1.0, step=len(sched) - 1,
                    reason="ok", umax=np.max(np.abs(u)),
                    yielded=int(np.sum(state["yld"])),
                    state=state)


def main():
    outdir = os.path.dirname(os.path.abspath(__file__))
    print(f"Analytic infinite-slope FS = {FS_ANALYTIC:.6f}")
    print(f"  sigma'_n(base) = {_sig_n:.4f} kPa, tau(base) = {_tau:.4f} kPa")

    # ---- seepage solve ----
    mesh0 = q4_data(4, 24, 6.0, HBAR)
    seep = solve_seepage(mesh0)
    nx0, ny0 = mesh0["nx"], mesh0["ny"]
    errs = []
    for iy in range(ny0 + 1):
        n = iy * mesh0["dy"]
        pex = GAM_W * (mesh0["h"] - n) * np.cos(BETA)
        for ix in range(nx0):
            errs.append(abs(seep["p_nodal"][iy * nx0 + ix] - pex))
    print(f"Seepage max nodal pressure error = {max(errs):.3e} kPa")
    # sample GP pressure
    p_gp = np.sum(mesh0["N"] *
                  seep["p_nodal"][mesh0["dofs"][:, ::2] // 2], axis=1)
    # compute exact GP n coordinates for verification
    # (evaluate n at GPs)
    gp = 1.0 / np.sqrt(3.0)
    gps = [(-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp)]
    n_gp = []
    for ey in range(ny0):
        for ex in range(nx0):
            for (xi, eta) in gps:
                n_gp.append((ey + 0.5 * (1 + eta)) * mesh0["dy"])
    p_exact_gp = GAM_W * (mesh0["h"] - np.array(n_gp)) * np.cos(BETA)
    print(f"Seepage max GP pressure error = {np.max(np.abs(p_gp - p_exact_gp)):.3e} kPa")

    # ---- elastic gravity check at F large (no yielding) ----
    fe = SlopeFE(nx=4, ny=24, Ls=6.0)
    c_el = 1e9
    phi_el = 0.0
    ok, u_el, state_el, it, rn = fe.solve_step(
        np.zeros(fe.ndof), 0.0, 1.0, c_el, phi_el, tol=1e-10, maxit=10)
    print(f"Elastic check converged={ok} it={it} res={rn:.2e}")
    # sample stress at GPs; compare base-ish values
    sig = state_el["sig"]
    print(f"  elastic sig_xx range {sig[:,0].min():.3f}..{sig[:,0].max():.3f}")
    print(f"  elastic sig_yy range {sig[:,1].min():.3f}..{sig[:,1].max():.3f}")
    print(f"  elastic tau_xy range {sig[:,2].min():.3f}..{sig[:,2].max():.3f}")
    print(f"  expected base sig_yy ~ {-_sig_n:.3f}, tau ~ {_tau:.3f}")

    # ---- strength reduction: bisection ----
    # First quick check at F=1.0 and bracket
    def trial(F, ny=24, nx=4, nsteps=4, npost=12, verbose=False):
        m = SlopeFE(nx=nx, ny=ny, Ls=6.0)
        res = m.run_strength_reduction(F, nsteps=nsteps, tol=1e-5,
                                       maxit=30, npost=npost, verbose=verbose)
        return res

    print("\nQuick trial F=1.0")
    r1 = trial(1.0)
    print("  ", {k: r1[k] for k in ("converged", "umax", "reason", "step") if k in r1})
    print("Quick trial F=1.5")
    r15 = trial(1.5, verbose=False)
    print("  ", {k: r15[k] for k in ("converged", "umax", "reason", "step") if k in r15})

    # bisection using converged/failed criterion, but distinguish convergence near limit
    lo, hi = 1.0, 1.5
    # ensure lo converges and hi fails
    hist = []
    for k in range(14):
        mid = 0.5 * (lo + hi)
        r = trial(mid, nsteps=4, npost=16)
        ok = r["converged"]
        hist.append((mid, ok, r.get("umax", np.nan), r.get("reason", "")))
        print(f"bisect {k:2d}: F={mid:.6f} conv={ok} umax={r.get('umax',0):.4g} "
              f"reason={r.get('reason','')} step={r.get('step','')}")
        if ok:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-4:
            break
    FS_num = 0.5 * (lo + hi)
    print(f"\nFE SSR FS in [{lo:.6f}, {hi:.6f}], midpoint {FS_num:.6f}")
    print(f"Analytic FS = {FS_ANALYTIC:.6f}, diff = {FS_num - FS_ANALYTIC:+.6f}")

    # mesh convergence runs near final (use a few F values? do bisection coarse)
    mesh_results = []
    for (nx, ny) in [(2, 8), (2, 16), (4, 24), (4, 32)]:
        # solve at F slightly below analytic (known converged) and above
        Ftest = FS_ANALYTIC - 0.02
        m = SlopeFE(nx=nx, ny=ny)
        r = m.run_strength_reduction(Ftest, nsteps=4, tol=1e-5, maxit=30,
                                     npost=12)
        # also find upper bracket quickly? just record convergence & max disp
        Fhi = FS_ANALYTIC + 0.02
        rhi = m.run_strength_reduction(Fhi, nsteps=4, tol=1e-5, maxit=30,
                                       npost=12)
        print(f"mesh {nx}x{ny}: F-={Ftest:.4f} conv={r['converged']} "
              f"umax={r['umax']:.3g}; F+={Fhi:.4f} conv={rhi['converged']}")
        mesh_results.append(dict(nx=nx, ny=ny, F_lo=Ftest, conv_lo=r["converged"],
                                 umax_lo=float(r["umax"]),
                                 F_hi=Fhi, conv_hi=rhi["converged"],
                                 umax_hi=float(rhi["umax"])))

    # save results
    result = dict(
        factor_of_safety_analytic=float(FS_ANALYTIC),
        factor_of_safety_fe=float(FS_num),
        bracket=[float(lo), float(hi)],
        sigma_n_base_kPa=float(_sig_n),
        tau_base_kPa=float(_tau),
        seepage_max_pressure_error_kPa=float(max(errs)),
        bisection_history=[dict(F=float(a), converged=bool(b),
                                umax=float(c), reason=d) for a,b,c,d in hist],
        mesh_results=mesh_results,
    )
    with open(os.path.join(outdir, "results.json"), "w") as f:
        json.dump(result, f, indent=2)

    # plot p field and shear stress / displacement from a representative run
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
    nvals = seep["ncoord"][:nx0, 1]
    pvals = seep["p_nodal"][:nx0]
    ax[0].plot(pvals, nvals, "o-", label="FE seepage")
    nn = np.linspace(0, HBAR, 50)
    ax[0].plot(GAM_W * (HBAR - nn) * np.cos(BETA), nn, "--",
               label="p = $\\gamma_w(h-n)\\cos\\beta$")
    ax[0].set_xlabel("pore pressure (kPa)")
    ax[0].set_ylabel("normal distance from bedrock n (m)")
    ax[0].legend()
    ax[0].grid(alpha=0.3)
    ax[0].set_title("Steady slope-parallel seepage")
    # strength reduction curve: run several F and record max displacement at equilibrium
    Fs = np.linspace(1.0, FS_ANALYTIC * 1.1, 12)
    umaxs = []
    for Fv in Fs:
        r = trial(Fv, ny=24, nx=4, nsteps=3, npost=8)
        umaxs.append(r["umax"] if r["converged"] else np.nan)
    umaxs = np.array(umaxs)
    ax[1].plot(Fs, umaxs, "o-")
    mask = np.isfinite(umaxs) & (umaxs > 0)
    if np.any(mask):
        ax[1].set_yscale("log")
    ax[1].axvline(FS_ANALYTIC, color="r", ls="--", label="analytic FS")
    ax[1].set_xlabel("strength reduction factor F")
    ax[1].set_ylabel("max displacement magnitude (m)")
    ax[1].grid(alpha=0.3)
    ax[1].legend()
    ax[1].set_title("Strength reduction response")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "seepage_and_ssr.png"), dpi=150)
    print("\nSaved results.json and seepage_and_ssr.png")


if __name__ == "__main__":
    main()
