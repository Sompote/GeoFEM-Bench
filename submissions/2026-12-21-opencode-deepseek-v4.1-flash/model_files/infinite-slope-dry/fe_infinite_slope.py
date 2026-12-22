#!/usr/bin/env python3
"""
2D plane-strain finite-element strength-reduction analysis of a dry infinite
slope on rough rigid bedrock.

Slope-aligned coordinates: x downslope, y normal to slope (downward from the
ground surface).  The mesh is periodic in x (tied/periodic boundary), fixed
at the bedrock (y = H*cos(beta)), and free at the ground surface (y = 0).

Constitutive model: elastic-perfectly-plastic Mohr-Coulomb, non-associated
plastic potential with dilatancy angle psi = 0.  Plane strain is enforced in
the out-of-plane (along-strike) direction.  Small strains.

Strength reduction: c -> c/F, tan(phi) -> tan(phi)/F, solved by incremental
Newton iterations with implicit return mapping.  Failure is identified by
non-convergence / blow-up of displacement as F increases.

Units: kN, m, kPa.
"""
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


# ----------------------------------------------------------------------------
# Problem parameters
# ----------------------------------------------------------------------------
BETA = math.radians(25.0)       # slope angle
H_VERT = 4.0                    # vertical soil thickness (m)
GAMMA = 19.0                    # unit weight (kN/m3)
C0 = 5.0                        # cohesion (kPa)
PHI0 = math.radians(30.0)       # friction angle
PSI = 0.0                       # dilatancy angle (rad)
E = 20000.0                     # Young's modulus (kPa)
NU = 0.3                        # Poisson's ratio

H_NORMAL = H_VERT * math.cos(BETA)   # normal thickness (m)

LAM = E * NU / ((1.0 + NU) * (1.0 - 2.0 * NU))
G = E / (2.0 * (1.0 + NU))
D_EL = np.array([
    [LAM + 2.0 * G, LAM, 0.0],
    [LAM, LAM + 2.0 * G, 0.0],
    [0.0, 0.0, G],
], dtype=float)


# ----------------------------------------------------------------------------
# Mesh and finite-element operators (structured periodic Q4 mesh)
# ----------------------------------------------------------------------------
class Mesh:
    def __init__(self, nx, ny, lx):
        self.nx = nx
        self.ny = ny
        self.lx = lx
        self.ly = H_NORMAL
        self.nnodes = nx * (ny + 1)
        self.ndof = 2 * self.nnodes
        self.nelem = nx * ny

        # node indexing: node(i,j), i=0..nx-1 periodic, j=0..ny (j=ny bedrock)
        elems = []
        for i in range(nx):
            ip = (i + 1) % nx
            for j in range(ny):
                n0 = i * (ny + 1) + j
                n1 = ip * (ny + 1) + j
                n2 = ip * (ny + 1) + j + 1
                n3 = i * (ny + 1) + j + 1
                elems.append([n0, n1, n2, n3])
        self.elems = np.array(elems, dtype=int)             # (nelem,4)
        edofs = np.empty((self.nelem, 8), dtype=int)
        for a in range(4):
            edofs[:, 2 * a] = 2 * self.elems[:, a]
            edofs[:, 2 * a + 1] = 2 * self.elems[:, a] + 1
        self.edofs = edofs

        # fixed bedrock nodes (j = ny)
        fixed = []
        for i in range(nx):
            n = i * (ny + 1) + ny
            fixed.extend([2 * n, 2 * n + 1])
        self.fixed = np.array(sorted(fixed), dtype=int)
        mask = np.ones(self.ndof, dtype=bool)
        mask[self.fixed] = False
        self.free = np.nonzero(mask)[0]

        self._build_B()

    def _build_B(self):
        xe = self.lx / self.nx
        ye = self.ly / self.ny
        gp = 1.0 / math.sqrt(3.0)
        pts = [(-gp, -gp), (gp, -gp), (gp, gp), (-gp, gp)]
        Bs = np.zeros((4, 3, 8), dtype=float)
        for ig, (xi, eta) in enumerate(pts):
            dN_dxi = 0.25 * np.array([
                -(1 - eta), (1 - eta), (1 + eta), -(1 + eta)
            ])
            dN_deta = 0.25 * np.array([
                -(1 - xi), -(1 + xi), (1 + xi), (1 - xi)
            ])
            dN_dx = dN_dxi * (2.0 / xe)
            dN_dy = dN_deta * (2.0 / ye)
            B = np.zeros((3, 8))
            for a in range(4):
                B[0, 2 * a] = dN_dx[a]
                B[1, 2 * a + 1] = dN_dy[a]
                B[2, 2 * a] = dN_dy[a]
                B[2, 2 * a + 1] = dN_dx[a]
            Bs[ig] = B
        # same B for every element (uniform rectangular periodic grid)
        self.B_all = np.broadcast_to(Bs[None, :, :, :],
                                     (self.nelem, 4, 3, 8)).copy()
        self.w = (xe * ye) / 4.0          # Gauss weight * detJ for each gp

        # body-force nodal load template (consistent Q4 load)
        self.f_body_unit = np.zeros(self.ndof)
        fnode = np.array([xe * ye / 4.0] * 4)
        for a in range(4):
            np.add.at(self.f_body_unit, 2 * self.elems[:, a], fnode[a])
            np.add.at(self.f_body_unit, 2 * self.elems[:, a] + 1, fnode[a])


# ----------------------------------------------------------------------------
# Plane-strain Mohr-Coulomb return mapping (2D in-plane principals)
# ----------------------------------------------------------------------------
def mc_params(F):
    c = C0 / F
    tanphi = math.tan(PHI0) / F
    phi = math.atan(tanphi)
    Nphi = (1.0 + math.sin(phi)) / (1.0 - math.sin(phi))
    Npsi = (1.0 + math.sin(PSI)) / (1.0 - math.sin(PSI))
    k = 2.0 * c * math.sqrt(Nphi)
    return Nphi, Npsi, k


def return_mapping(strain, epsp_old, mat):
    """
    strain, epsp: arrays (...,3) with engineering shear gamma_xy.
    Returns stress (...,3) tensile-positive, epsp_new (...,3).
    """
    Nphi, Npsi, k = mat
    eps_el = strain - epsp_old
    sig_tr = eps_el @ D_EL.T                 # (...,3)

    sxx = sig_tr[..., 0]
    syy = sig_tr[..., 1]
    sxy = sig_tr[..., 2]
    m = 0.5 * (sxx + syy)
    dd = 0.5 * (sxx - syy)
    R = np.sqrt(dd * dd + sxy * sxy)
    p1 = m + R
    p2 = m - R
    f = Nphi * p1 - p2 - k

    sig = sig_tr.copy()
    epsp = epsp_old.copy()

    active = f > 1e-10
    if np.any(active):
        sa = sig_tr[active]
        sxxa = sa[:, 0]
        syya = sa[:, 1]
        sxya = sa[:, 2]
        ma = 0.5 * (sxxa + syya)
        da = 0.5 * (sxxa - syya)
        Ra = np.sqrt(da * da + sxya * sxya)
        p1a = ma + Ra
        p2a = ma - Ra
        fa = Nphi * p1a - p2a - k
        # cos/sin of 2 theta and of theta
        cos2 = np.where(Ra > 0, da / np.maximum(Ra, 1e-30), 1.0)
        sin2 = np.where(Ra > 0, sxya / np.maximum(Ra, 1e-30), 0.0)
        c2 = np.clip(0.5 * (1.0 + cos2), 0.0, 1.0)
        s2 = np.clip(0.5 * (1.0 - cos2), 0.0, 1.0)
        cs = np.where(np.abs(cos2 + 1.0) > 1e-14,
                      0.5 * sin2, 0.0)
        # principal plastic flow gradients (tension-positive, p1 >= p2)
        a1 = Npsi
        a2 = -1.0
        n1 = Nphi
        n2 = -1.0
        D2 = np.array([[LAM + 2.0 * G, LAM],
                       [LAM, LAM + 2.0 * G]])
        # vectorised
        d1 = (LAM + 2.0 * G) * a1 + LAM * a2
        d2 = LAM * a1 + (LAM + 2.0 * G) * a2
        den = n1 * d1 + n2 * d2
        dl = fa / den
        p1c = p1a - dl * d1
        p2c = p2a - dl * d2
        mc = 0.5 * (p1c + p2c)
        Rc = 0.5 * (p1c - p2c)
        sxxc = mc + Rc * cos2
        syyc = mc - Rc * cos2
        sxyc = Rc * sin2
        sig[active, 0] = sxxc
        sig[active, 1] = syyc
        sig[active, 2] = sxyc
        dep_xx = dl * (a1 * c2 + a2 * s2)
        dep_yy = dl * (a1 * s2 + a2 * c2)
        dgam = dl * 2.0 * (a1 - a2) * cs
        epsp[active, 0] += dep_xx
        epsp[active, 1] += dep_yy
        epsp[active, 2] += dgam
    return sig, epsp


def algorithmic_tangent(strain, epsp_old, mat, delta=1e-7):
    """Finite-difference algorithmic tangent d sigma / d strain at fixed epsp_old."""
    # strain shape (ngp,3)
    ngp = strain.shape[0]
    base = return_mapping(strain, epsp_old, mat)[0]
    Dtan = np.zeros((ngp, 3, 3))
    for j in range(3):
        st = strain.copy()
        st[:, j] += delta
        pert = return_mapping(st, epsp_old, mat)[0]
        Dtan[:, :, j] = (pert - base) / delta
    return Dtan


# ----------------------------------------------------------------------------
# FE assembly and Newton solver
# ----------------------------------------------------------------------------
class SolidModel:
    def __init__(self, mesh, mat, body=(0.0, 0.0)):
        self.mesh = mesh
        self.mat = mat
        self.body = np.array(body, dtype=float)
        # assemble body force into dof vector
        fe = np.zeros(mesh.ndof)
        fe[0::2] = self.body[0] * mesh.f_body_unit[0::2]
        fe[1::2] = self.body[1] * mesh.f_body_unit[1::2]
        self.fext = fe

    def strains(self, u):
        m = self.mesh
        ue = u[m.edofs]                      # (nelem,8)
        eps = np.einsum('egij,ej->egi', m.B_all, ue)  # (nelem,4,3)
        return eps.reshape(-1, 3)

    def internal_and_state(self, u, epsp_prev_flat):
        eps = self.strains(u)
        sig, epsp_new = return_mapping(eps, epsp_prev_flat, self.mat)
        m = self.mesh
        sig_e = sig.reshape(m.nelem, 4, 3)
        f_e = np.einsum('egij,egi->ej', m.B_all, sig_e) * m.w
        fint = np.zeros(m.ndof)
        np.add.at(fint, m.edofs.ravel(), f_e.ravel())
        return fint, sig, epsp_new, eps

    def tangent_matrix(self, eps, epsp_prev_flat):
        m = self.mesh
        Dtan = algorithmic_tangent(eps, epsp_prev_flat, self.mat)
        D_e = Dtan.reshape(m.nelem, 4, 3, 3)
        # element stiffness (nelem,8,8)
        Ke = np.einsum('egia,egij,egjb->eab', m.B_all, D_e, m.B_all) * m.w
        ed = m.edofs
        rows = np.repeat(ed[:, :, None], 8, axis=2)
        cols = np.repeat(ed[:, None, :], 8, axis=1)
        K = coo_matrix((Ke.ravel(), (rows.ravel(), cols.ravel())),
                       shape=(m.ndof, m.ndof)).tocsr()
        return K, Dtan


def solve_equilibrium(model, u0, epsp_prev, maxit=60, tol=1e-7,
                      verbose=False, monitor=False):
    """
    Newton solve for fixed material parameters and current external load.
    epsp_prev is the converged plastic strain from the previous step/state
    (flat ngp,3).  Returns (converged, u, epsp_new, stats).
    """
    m = model.mesh
    u = u0.copy()
    free = m.free
    fint, sig, epsp_new, eps = model.internal_and_state(u, epsp_prev)
    r = fint - model.fext
    rnorm0 = max(np.linalg.norm(model.fext[free]), 1e-12)
    res_hist = []
    conv = False
    for it in range(maxit):
        rn = np.linalg.norm(r[free])
        res_hist.append(float(rn))
        if verbose:
            print(f'   it {it:2d} |r|={rn:.4e} rel={rn/rnorm0:.2e} '
                  f'|u|max={np.max(np.abs(u)):.4e}')
        if rn <= tol * rnorm0 or rn < 1e-10:
            conv = True
            break
        K, Dtan = model.tangent_matrix(eps, epsp_prev)
        Kff = K[free][:, free]
        try:
            du_f = spsolve(Kff, -r[free])
        except Exception:
            return False, u, epsp_new, {'res': res_hist, 'reason': 'solve'}
        if not np.all(np.isfinite(du_f)):
            return False, u, epsp_new, {'res': res_hist, 'reason': 'nan'}
        du = np.zeros(m.ndof)
        du[free] = du_f
        # damped update if needed (line search on residual norm)
        alpha = 1.0
        accepted = False
        for _ in range(12):
            ut = u + alpha * du
            ft, st, ept, epst = model.internal_and_state(ut, epsp_prev)
            rt = ft - model.fext
            if np.linalg.norm(rt[free]) < (1.0 - 1e-4 * alpha) * rn or \
               np.linalg.norm(rt[free]) < tol * rnorm0:
                accepted = True
                break
            alpha *= 0.5
        if not accepted:
            # accept tiny step? treat as nonconvergence if no progress
            ut = u + alpha * du
            ft, st, ept, epst = model.internal_and_state(ut, epsp_prev)
            rt = ft - model.fext
            if np.linalg.norm(rt[free]) > 10.0 * rn:
                return False, u, epsp_new, {'res': res_hist,
                                            'reason': 'line_search'}
        u = ut
        fint, sig, epsp_new, eps = ft, st, ept, epst
        r = rt
        if np.max(np.abs(u)) > 1e3:
            return False, u, epsp_new, {'res': res_hist, 'reason': 'blowup'}
    else:
        rn = np.linalg.norm(r[free])
        conv = rn <= tol * rnorm0 or rn < 1e-10
    stats = {'res': res_hist, 'iters': len(res_hist),
             'umax': float(np.max(np.abs(u))) if len(u) else 0.0}
    return conv, u, epsp_new, stats


def gravity_bc():
    bx = GAMMA * math.sin(BETA)
    by = GAMMA * math.cos(BETA)
    return bx, by


def run_gravity_to_F(mesh, F, nsteps=10, nx=None, verbose=False):
    """Apply gravity incrementally at fixed strength reduction factor F."""
    mat = mc_params(F)
    bx, by = gravity_bc()
    model = SolidModel(mesh, mat, body=(bx, by))
    u = np.zeros(mesh.ndof)
    epsp = np.zeros((mesh.nelem * 4, 3))
    ffull = model.fext.copy()
    for istep in range(1, nsteps + 1):
        lam = istep / nsteps
        model.fext = lam * ffull
        conv, u, epsp, stats = solve_equilibrium(model, u, epsp,
                                                maxit=80, tol=1e-7,
                                                verbose=verbose)
        if verbose:
            print(f'F={F:.4f} gravity step {istep}/{nsteps}: conv={conv} '
                  f'iters={stats.get("iters")} umax={stats.get("umax"):.3e}')
        if not conv:
            return False, model, u, epsp, stats
    return True, model, u, epsp, {'umax': float(np.max(np.abs(u)))}


def run_ssr_continuation(mesh, F_values, ngrav=10, verbose=True):
    """Standard strength reduction: gravity at F=1, then increase F."""
    results = []
    # First gravity at F=1
    ok, model, u, epsp, st = run_gravity_to_F(mesh, 1.0, nsteps=ngrav,
                                              verbose=verbose)
    if not ok:
        print('Gravity loading did not converge at F=1!')
        return results
    print(f'Gravity loaded at F=1: umax={np.max(np.abs(u)):.5e}')
    for F in F_values:
        mat = mc_params(F)
        bx, by = gravity_bc()
        model = SolidModel(mesh, mat, body=(bx, by))
        conv, u_new, epsp_new, stats = solve_equilibrium(
            model, u, epsp, maxit=100, tol=1e-7, verbose=verbose)
        umax = float(np.max(np.abs(u_new)))
        results.append({'F': F, 'conv': conv, 'iters': stats.get('iters'),
                        'umax': umax, 'reason': stats.get('reason','')})
        print(f'SSR F={F:.4f}: conv={conv} iters={stats.get("iters")} '
              f'umax={umax:.4e} reason={stats.get("reason","")}')
        if not conv:
            break
        u, epsp = u_new, epsp_new
    return results


if __name__ == '__main__':
    t0 = time.time()
    nx, ny, lx = 4, 24, 4.0
    mesh = Mesh(nx, ny, lx)
    print(f'mesh nx={nx} ny={ny} nelem={mesh.nelem} ndof={mesh.ndof} '
          f'free={len(mesh.free)}')
    # Elastic test with huge strength (F tiny? Actually F=0 not; use large c)
    mat_el = (1e6, 1.0, 0.0)  # Nphi ~? not used if no yield; make mat with high k
    # build elastic-only by huge k with Nphi=3
    mat_el = (3.0, 1.0, 1e9)
    bx, by = gravity_bc()
    model = SolidModel(mesh, mat_el, body=(bx, by))
    u0 = np.zeros(mesh.ndof)
    epsp0 = np.zeros((mesh.nelem * 4, 3))
    conv, u, epsp, stats = solve_equilibrium(model, u0, epsp0, maxit=10,
                                             tol=1e-9, verbose=True)
    print('elastic conv', conv, stats)
    eps = model.strains(u)
    sig, _ = return_mapping(eps, epsp0, model.mat)
    # compare bottom stress at gauss points (nearest to base)
    print('max |u|', np.max(np.abs(u)))
    print('sig min syy, max |sxy|', sig[:, 1].min(), np.abs(sig[:, 2]).max())
    print('analytical syy bottom', -GAMMA * H_NORMAL * math.cos(BETA),
          'sxy', GAMMA * H_NORMAL * math.sin(BETA))
    # run plastic gravity at F=1
    ok, model, u, epsp, st = run_gravity_to_F(mesh, 1.0, nsteps=10,
                                              verbose=True)
    print('F=1 gravity ok', ok, st)
    print('elapsed', time.time() - t0)
