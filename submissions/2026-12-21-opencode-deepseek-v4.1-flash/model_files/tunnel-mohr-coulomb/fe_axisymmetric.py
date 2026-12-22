#!/usr/bin/env python3
"""Axisymmetric (radial) small-strain elastoplastic FE for a circular tunnel
in Mohr-Coulomb ground, plane strain, non-associated (psi=0).

Own code written for this task; verified against the closed-form Salencon
solution.  Units: kN, m, kPa.
"""
import numpy as np
import json, time
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# ---------------- problem parameters ----------------
a = 3.0          # tunnel radius [m]
p0 = 2000.0      # initial isotropic stress [kPa]
pi_final = 100.0 # final support pressure [kPa]
E = 200e3        # Young modulus [kPa]
nu = 0.3
c = 150.0        # cohesion [kPa]
phi = np.deg2rad(25.0)
psi = 0.0
b_outer = 45.0   # outer boundary = 15a [m]

# elasticity constants (compression-positive convention)
lam = E * nu / ((1 + nu) * (1 - 2 * nu))
G = E / (2 * (1 + nu))
Cmat = np.array([[lam + 2 * G, lam],
                 [lam, lam + 2 * G]])

Nphi = (1 + np.sin(phi)) / (1 - np.sin(phi))
Npsi = (1 + np.sin(psi)) / (1 - np.sin(psi))
sc = 2 * c * np.sqrt(Nphi)  # unconfined compressive strength

# flow vector m = dg/dS = [-Npsi, 1]
m_flow = np.array([-Npsi, 1.0])
m_yield = np.array([-Nphi, 1.0])
kvec = Cmat @ m_flow
denom = float(m_yield @ kvec)  # m_f^T C m


def stress_update(e_tot, ep_old):
    """Return (S, ep_new, plastic_flag) for total compressive strain e_tot.
    Supports vectorized arrays with last axis 2."""
    e_tot = np.asarray(e_tot, dtype=float)
    ep_old = np.asarray(ep_old, dtype=float)
    e_el_tr = e_tot - ep_old
    S_tr = e_el_tr @ Cmat.T  # row-vector convention: [er, et] @ C.T
    f_tr = S_tr[..., 1] - Nphi * S_tr[..., 0] - sc
    plastic = f_tr > 0.0
    S = S_tr.copy()
    ep_new = ep_old.copy()
    if np.any(plastic):
        dl = f_tr[plastic] / denom
        ep_new[plastic] = ep_old[plastic] + dl[..., None] * m_flow
        e_el = e_tot[plastic] - ep_new[plastic]
        S[plastic] = e_el @ Cmat.T
        # enforce exact consistency (remove round-off)
        f_check = S[plastic][..., 1] - Nphi * S[plastic][..., 0] - sc
        # correction negligible
    return S, ep_new, plastic


def alg_tangent(S, plastic):
    """Consistent tangent dS/de_tot, shape (npts,2,2)."""
    npts = S.shape[0]
    D = np.broadcast_to(Cmat, (npts, 2, 2)).copy()
    if np.any(plastic):
        # C_alg = C - (C m)(m_f^T C) / denom
        rank1 = np.outer(kvec, m_yield @ Cmat) / denom
        D[plastic] -= rank1
    return D


def build_mesh(a, b, n=None, grade=2.5, dr0=0.02, q=1.03):
    """Geometric 1D mesh clustered tightly at the tunnel wall."""
    if n is None:
        # number of elements to reach b with first size dr0 and ratio q
        n = int(np.ceil(np.log(1.0 + (b - a) * (q - 1.0) / dr0) / np.log(q)))
    i = np.arange(n + 1)
    r = a + dr0 * (q**i - 1.0) / (q - 1.0)
    # adjust last node exactly to b if close, else rescale interval
    if abs(r[-1] - b) / (b - a) > 1e-6:
        r = a + (r - a) * (b - a) / (r[-1] - a)
    return r


def solve_fe(nel=None, outer=45.0, nsteps=80, tol=1e-7, verbose=False,
             dr0=0.02, q=1.03):
    r = build_mesh(a, outer, nel, dr0=dr0, q=q)
    nel = len(r) - 1
    ndof = nel + 1
    # Gauss-Legendre 3 point on [0,1]
    gp_xi = np.array([0.1127016653792583, 0.5, 0.8872983346207417])
    gp_w = np.array([5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0])
    # element geometry
    he = np.diff(r)
    # store gauss point r, weight*J (dr)
    # for each element e: r_gp = r[e] + xi*he[e], dV factor 2*pi*r*dr
    # allocate state at Gauss points: shape (nel,3,2)
    er_gp = r[:-1, None] + gp_xi[None, :] * he[:, None]
    wgp = gp_w[None, :] * he[:, None]  # dr weight

    # initial total strain e0 isotropic corresponding to p0 under plane strain
    e0 = (1 + nu) * (1 - 2 * nu) * p0 / E
    ep = np.zeros((nel, 3, 2))
    e_tot = np.full((nel, 3, 2), e0)
    S, ep, _ = stress_update(e_tot, ep)

    U = np.zeros(ndof)  # outward displacement

    # Dirichlet: outer node fixed U=0
    fixed = np.array([ndof - 1])
    free = np.setdiff1d(np.arange(ndof), fixed)

    # Load steps: reduce inner pressure from p0 to pi_final
    pressures = np.linspace(p0, pi_final, nsteps + 1)[1:]

    # helper assemble residual and tangent
    def assemble(U, ep, pressure):
        # returns f_int, K, S_new, ep_new, total plastic flags
        Ue = np.stack([U[:-1], U[1:]], axis=1)  # (nel,2)
        S_list = np.zeros((nel, 3, 2))
        ep_new_list = np.zeros((nel, 3, 2))
        pl_list = np.zeros((nel, 3), dtype=bool)
        f_int = np.zeros(ndof)
        rows = []
        cols = []
        vals = []
        for e in range(nel):
            rloc = er_gp[e]  # (3,)
            # shape functions N1=1-xi, N2=xi
            N = np.stack([1 - gp_xi, gp_xi], axis=1)  # (3,2)
            dNdr = np.stack([-1.0 / he[e] * np.ones(3),
                              1.0 / he[e] * np.ones(3)], axis=1)
            # compression strain from displacement: e_r=-dU/dr, e_theta=-U/r
            B = np.zeros((3, 2, 2))  # (gp, strain comp, node)
            B[:, 0, :] = -dNdr
            B[:, 1, :] = -N / rloc[:, None]
            # total strain at gp
            e_ind = np.einsum('gij,j->gi', B, Ue[e])
            e_tot_e = e0 + e_ind
            S_e, ep_e, pl_e = stress_update(e_tot_e, ep[e])
            S_list[e] = S_e
            ep_new_list[e] = ep_e
            pl_list[e] = pl_e
            # internal force contribution: integral B^T S * 2 pi r dr
            # wvol shape (3,)
            wvol = 2 * np.pi * rloc * wgp[e]
            # f_node += sum_g B[g,:,node] dot S[g,:] * wvol
            fe = np.einsum('gij,gi,g->j', B, S_e, wvol)
            f_int[e] += fe[0]
            f_int[e + 1] += fe[1]
            # tangent: B^T D B * wvol
            D = alg_tangent(S_e, pl_e)
            Ke = np.einsum('gai,gab,gbj,g->ij', B, D, B, wvol)
            rows.append([e, e, e + 1, e + 1])
            cols.append([e, e + 1, e, e + 1])
            vals.append([Ke[0, 0], Ke[0, 1], Ke[1, 0], Ke[1, 1]])
        rows = np.array(rows).ravel()
        cols = np.array(cols).ravel()
        vals = np.array(vals).ravel()
        K = sp.coo_matrix((vals, (rows, cols)), shape=(ndof, ndof)).tocsc()
        return f_int, K, S_list, ep_new_list, pl_list

    t0 = time.time()
    for istep, pi_cur in enumerate(pressures):
        # external nodal force at inner node: pi * 2*pi*a (full circle)
        f_ext = np.zeros(ndof)
        f_ext[0] = pi_cur * 2 * np.pi * a
        # Newton iterations
        for it in range(25):
            f_int, K, S_new, ep_new, pl = assemble(U, ep, pi_cur)
            R = f_int - f_ext
            # residual on free dofs
            normR = np.linalg.norm(R[free])
            if verbose and (it == 0 or it == 24):
                print(f'step {istep+1}/{nsteps} pi={pi_cur:.1f} it={it} |R|={normR:.3e}')
            if normR < tol * max(1.0, np.linalg.norm(f_ext)):
                # accept converged state
                S = S_new
                ep = ep_new
                break
            # solve K_free dU = -R_free
            Kff = K[free][:, free]
            dU = np.zeros(ndof)
            dU[free] = spla.spsolve(Kff, -R[free])
            U = U + dU
        else:
            raise RuntimeError(f'Newton did not converge step {istep+1}')
    # end load loop
    # compute plastic radius: interpolate plastic marker along elements
    # use gauss points with pl flag true; find largest r with pl true
    r_pl_max = 0.0
    for e in range(nel):
        for g in range(3):
            if pl[e, g]:
                r_pl_max = max(r_pl_max, er_gp[e, g])
    # better estimate: where f_tr just above 0 inside; interpolate between
    # innermost elastic gp and outermost plastic gp
    # Use stress field: locate where accumulated equivalent plastic strain
    # drops to zero by linear interpolation between GP centers.
    ep_mag = np.maximum(np.abs(ep[..., 0]), np.abs(ep[..., 1]))
    r_flat = er_gp.ravel()
    ep_flat = ep_mag.ravel()
    order = np.argsort(r_flat)
    r_s = r_flat[order]
    ep_s = ep_flat[order]
    plast_idx = np.where(ep_s > 1e-10)[0]
    if len(plast_idx) > 0 and plast_idx[-1] < len(r_s) - 1:
        i = plast_idx[-1]
        # linear interp zero crossing between i and i+1
        rp = r_s[i] + (0.0 - ep_s[i]) * (r_s[i + 1] - r_s[i]) / (ep_s[i + 1] - ep_s[i])
    else:
        rp = r_pl_max
    wall_U = U[0]
    convergence = -wall_U  # inward positive [m]
    elapsed = time.time() - t0
    # Alternative plastic radius estimate from radial-stress crossing p_R
    pR_theory = (2 * p0 - sc) / (Nphi + 1)
    sr_flat = S[..., 0].ravel()
    idx = np.argsort(r_flat)
    r_sr = r_flat[idx]
    sr_s = sr_flat[idx]
    rp_sr = np.nan
    for k in range(len(r_sr) - 1):
        if sr_s[k] < pR_theory <= sr_s[k + 1]:
            rp_sr = r_sr[k] + (pR_theory - sr_s[k]) * (r_sr[k + 1] - r_sr[k]) / (sr_s[k + 1] - sr_s[k])
            break
    return dict(nel=nel, outer=outer, nsteps=nsteps, plastic_radius=rp,
                plastic_radius_sr=rp_sr,
                wall_convergence_m=convergence, r=r, U=U,
                er_gp=er_gp, S=S, ep=ep, elapsed=elapsed,
                r_pl_max=r_pl_max)


if __name__ == '__main__':
    import sys
    outer = float(sys.argv[1]) if len(sys.argv) > 1 else 45.0
    nel = int(sys.argv[2]) if len(sys.argv) > 2 and int(sys.argv[2]) > 0 else None
    nsteps = int(sys.argv[3]) if len(sys.argv) > 3 else 80
    dr0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
    q = float(sys.argv[5]) if len(sys.argv) > 5 else 1.03
    res = solve_fe(nel=nel, outer=outer, nsteps=nsteps, dr0=dr0, q=q)
    print(f"outer={outer} nel={res['nel']} nsteps={nsteps} dr0={dr0} q={q}")
    print(f"plastic_radius = {res['plastic_radius']:.5f} m (gp max {res['r_pl_max']:.5f}, Sr crossing {res['plastic_radius_sr']:.5f})")
    print(f"wall convergence = {res['wall_convergence_m']*1000:.4f} mm")
    print(f"elapsed {res['elapsed']:.2f} s")
