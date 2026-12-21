#!/usr/bin/env python3
"""
Axisymmetric small-strain elastoplastic FEM for a circular tunnel in
undrained Tresca clay (plane strain, radial 1-D finite elements with
axisymmetric weight r dr).

Tension-positive sign convention internally.  The initial state is the
uniform isotropic total stress sigma = -p0 I with zero displacement and
zero plastic strain.  The cavity pressure is reduced from p0 to p_final
in load increments.  Perfectly plastic Tresca with associated flow,
yield |(sigma_r - sigma_theta)/2| <= cu (sigma_z stays intermediate).

Units: kPa, m.
"""
import json
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def make_mesh(a, R, n, grade=4.0):
    """1-D mesh on [a,R] graded towards the tunnel wall (a).

    Uses t = (exp(beta*s)-1)/(exp(beta)-1), s in [0,1]; beta=grade
    gives smoothly graded element sizes (ratio ~ exp(beta) over the
    whole radial span, modest clustering inside the plastic zone).
    """
    s = np.linspace(0.0, 1.0, n + 1)
    beta = float(grade)
    if beta <= 1e-9:
        t = s
    else:
        t = (np.exp(beta * s) - 1.0) / (np.exp(beta) - 1.0)
    return a + (R - a) * t


def solve_fem(a=3.0, R=90.0, n_el=600, n_steps=120,
              p0=250.0, p_final=100.0, cu=60.0, G=6000.0, nu=0.49,
              tol=1e-9, maxit=40, verbose=False, alpha=0.02):
    E = 2.0 * G * (1.0 + nu)
    lam = 2.0 * G * nu / (1.0 - 2.0 * nu)
    # plane-strain 2-D elastic matrix in (eps_r, eps_theta)
    C = np.array([[lam + 2.0 * G, lam],
                  [lam, lam + 2.0 * G]])

    r = make_mesh(a, R, n_el)
    n_nodes = n_el + 1
    h = np.diff(r)

    # precompute element quadrature data (2-pt Gauss)
    gp = np.array([-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)])
    el_data = []
    for e in range(n_el):
        r1, r2 = r[e], r[e + 1]
        he = r2 - r1
        # Gauss point coordinates, weights on [r1,r2]
        rg = 0.5 * (r1 + r2) + 0.5 * he * gp
        wg = 0.5 * he * np.array([1.0, 1.0])
        # shape functions and derivatives at Gauss points
        N = np.zeros((2, 2))       # N[g, node_local]
        dN = np.zeros((2, 2))
        for g in range(2):
            xi = gp[g]
            N[g, 0] = (1 - xi) / 2
            N[g, 1] = (1 + xi) / 2
            dN[g, 0] = -1.0 / he
            dN[g, 1] = 1.0 / he
        # B(g) maps local u -> [eps_r, eps_theta]
        # eps_r = dN.u ; eps_theta = N.u / r
        B = np.zeros((2, 2, 2))  # B[g, component, local_node]
        for g in range(2):
            B[g, 0, :] = dN[g, :]
            B[g, 1, :] = N[g, :] / rg[g]
        el_data.append((e, r1, r2, rg, wg, B))

    # state at Gauss points (2 per element)
    n_gp = 2 * n_el
    ep_r = np.zeros(n_gp)
    ep_t = np.zeros(n_gp)

    u = np.zeros(n_nodes)

    def assemble(u_vec, state_ep, update=False, tangent=True):
        """Return residual vector and tangent matrix (and new state if update)."""
        n_dof = n_nodes
        rows = []
        cols = []
        vals = []
        F = np.zeros(n_dof)
        new_ep_r = state_ep[0].copy() if update else None
        new_ep_t = state_ep[1].copy() if update else None
        stress_out = np.zeros((n_gp, 3))
        yield_state = np.zeros(n_gp, dtype=bool)

        for e, r1, r2, rg, wg, B in el_data:
            dofs = np.array([e, e + 1])
            ue = u_vec[dofs]
            for g in range(2):
                idx = 2 * e + g
                eps = B[g] @ ue  # [eps_r, eps_theta]
                # trial elastic strain
                ee = np.array([eps[0] - state_ep[0][idx],
                               eps[1] - state_ep[1][idx]])
                # trial stress = -p0 [1,1] + C ee
                sig_tr = C @ ee - p0
                sr_tr, st_tr = sig_tr[0], sig_tr[1]
                m_tr = 0.5 * (sr_tr + st_tr)
                tau_tr = 0.5 * (sr_tr - st_tr)
                if abs(tau_tr) <= cu + 1e-12:
                    sr, st = sr_tr, st_tr
                    ep_r_new, ep_t_new = state_ep[0][idx], state_ep[1][idx]
                    plastic = False
                    Cs = C
                else:
                    sgn = np.sign(tau_tr)
                    dlam = (abs(tau_tr) - cu) / (2.0 * G)
                    ep_r_new = state_ep[0][idx] + sgn * dlam
                    ep_t_new = state_ep[1][idx] - sgn * dlam
                    m = m_tr
                    sr = m + sgn * cu
                    st = m - sgn * cu
                    plastic = True
                    # consistent tangent: d(tau)=0 -> both rows equal
                    # dm = (lam+G)(deps_r+deps_t)
                    lpG = lam + G
                    Cs = np.array([[lpG + alpha*G, lpG - alpha*G],
                                   [lpG - alpha*G, lpG + alpha*G]])
                # stress z
                # total ev from (eps - ep) is zero plastic vol, but use total
                epsv_e = (eps[0] - ep_r_new) + (eps[1] - ep_t_new)
                sz = -p0 + lam * epsv_e
                stress_out[idx] = [sr, st, sz]
                yield_state[idx] = plastic
                if update:
                    new_ep_r[idx] = ep_r_new
                    new_ep_t[idx] = ep_t_new

                w = wg[g] * rg[g]  # r dr (2*pi cancels)
                Bg = B[g]  # 2x2
                sig_g = np.array([sr, st])
                # internal force contribution: Bg^T sig * w
                f_loc = Bg.T @ sig_g * w
                F[dofs] += f_loc
                # tangent K = B^T Cs B * w
                K_loc = Bg.T @ Cs @ Bg * w
                for i in range(2):
                    for j in range(2):
                        rows.append(dofs[i]); cols.append(dofs[j])
                        vals.append(K_loc[i, j])
        K = sp.coo_matrix((vals, (rows, cols)), shape=(n_dof, n_dof)).tocsr()
        if update:
            return F, K, stress_out, yield_state, (new_ep_r, new_ep_t)
        return F, K, stress_out, yield_state, None

    # load stepping
    p_vals = np.linspace(p0, p_final, n_steps + 1)[1:]
    converged_steps = 0
    for istep, p in enumerate(p_vals):
        # RHS: prescribed radial stress increment at wall
        # total sigma_r(a) = -p; initial -p0; natural boundary term
        # weak form boundary = -a * sigma_r(a) * delta_u(a) -> use total F
        # We assemble total internal force (using total stress) and set
        # external traction at wall = +p (tension-positive traction on soil
        # is +p e_r), outer natural traction = -p0?  Instead, subtract
        # the initial uniform stress equilibrium by using total stress and
        # boundary traction +p at a and -p0 at R in the weak form:
        # internal (total) = boundary.  The outer traction on soil at R is
        # -p0 e_r.  We include it as an external vector.
        f_ext = np.zeros(n_nodes)
        f_ext[0] += a * p          # +a*p*delta_u(a) from inner boundary
        f_ext[-1] += -R * p0       # -R*p0*delta_u(R) from outer boundary

        # Newton iterations
        it = 0
        for it in range(maxit):
            F, K, stress_out, yield_state, _ = assemble(u, (ep_r, ep_t),
                                                       update=False)
            res = F - f_ext
            # Dirichlet? none; outer traction included.
            # Check: at initial u=0, total stress=-p0 everywhere:
            # F_i = integral (-p0)(N_i' + N_i/r) r dr
            #     = boundary? equals -p0*(...)+; with f_ext initial p=p0
            # works.
            # free DOFs all
            resn = np.linalg.norm(res)
            if resn < tol * max(1.0, np.linalg.norm(f_ext)):
                break
            try:
                du = spla.spsolve(K, -res)
            except Exception:
                du = spla.spsolve(K + 1e-8 * sp.eye(n_nodes), -res)
            if not np.all(np.isfinite(du)):
                raise RuntimeError("Non-finite Newton update")
            u = u + du
            if np.linalg.norm(du) < 1e-12 * max(1.0, np.linalg.norm(u)):
                break
        # update state and check convergence with final u
        F, K, stress_out, yield_state, new_state = assemble(u, (ep_r, ep_t),
                                                           update=True)
        ep_r, ep_t = new_state
        # one residual check
        res = F - f_ext
        resn = np.linalg.norm(res)
        if verbose:
            print(f"step {istep+1}/{len(p_vals)} p={p:.3f} iters={it+1} "
                  f"res={resn:.3e} u(a)={u[0]*1000:.4f} mm")
        if resn < 1e-6 * max(1.0, np.linalg.norm(f_ext)):
            converged_steps += 1
        else:
            # do additional Newton with updated state
            for it2 in range(maxit):
                F, K, stress_out, yield_state, _ = assemble(
                    u, (ep_r, ep_t), update=False)
                res = F - f_ext
                if np.linalg.norm(res) < tol * max(1.0, np.linalg.norm(f_ext)):
                    break
                du = spla.spsolve(K, -res)
                u = u + du
                F, K, stress_out, yield_state, new_state = assemble(
                    u, (ep_r, ep_t), update=True)
                ep_r, ep_t = new_state
            F, K, stress_out, yield_state, _ = assemble(
                u, (ep_r, ep_t), update=False)
            res = F - f_ext
            if np.linalg.norm(res) < 1e-6 * max(1.0, np.linalg.norm(f_ext)):
                converged_steps += 1
            if verbose:
                print(f"  extra: res={np.linalg.norm(res):.3e}")

    # final stress at gauss points
    F, K, stress_out, yield_state, _ = assemble(u, (ep_r, ep_t), update=False)
    res_final = np.linalg.norm(F - f_ext)
    # Gauss point radii
    rg_all = np.zeros(n_gp)
    for e, r1, r2, rg, wg, B in el_data:
        for g in range(2):
            rg_all[2 * e + g] = rg[g]
    tau = 0.5 * (stress_out[:, 0] - stress_out[:, 1])
    # plastic radius: furthest gauss point with |tau| >= cu - tol
    plast = np.abs(tau) >= cu * (1.0 - 1e-6)
    rp_gp = rg_all[plast].max() if np.any(plast) else a
    # interpolate crossing of |tau| = 0.999 cu between yielded and next
    # sort by radius
    order = np.argsort(rg_all)
    rr = rg_all[order]
    tt = np.abs(tau[order])
    rp_interp = a
    for k in range(len(rr) - 1):
        if tt[k] >= cu * (1 - 1e-8) and tt[k + 1] < cu * (1 - 1e-8):
            # linear interpolation between tt[k] (at yield) and tt[k+1]
            if abs(tt[k] - tt[k + 1]) > 1e-12:
                frac = (tt[k] - cu) / (tt[k] - tt[k + 1])
            else:
                frac = 0.0
            rp_interp = rr[k] + frac * (rr[k + 1] - rr[k])
            break
    # nodal radial stress at wall
    wall_disp = u[0] * 1000.0  # mm, outward positive; inward convergence = -u
    wall_convergence = -wall_disp
    # average tau in plastic zone, stress check
    max_tau = np.max(np.abs(tau))
    zmin_interm = True
    sz = stress_out[:, 2]
    for i in range(n_gp):
        pass
    return {
        "a": a, "R": R, "n_el": n_el, "n_steps": n_steps,
        "wall_convergence_mm": wall_convergence,
        "u_wall_m": u[0],
        "plastic_radius_m": rp_interp,
        "rp_last_yielded_gp": rp_gp,
        "max_abs_tau": max_tau,
        "res_final": res_final,
        "converged_steps": converged_steps,
        "n_steps_total": len(p_vals),
        "rg": rg_all,
        "sr": stress_out[:, 0],
        "st": stress_out[:, 1],
        "sz": stress_out[:, 2],
        "yield": plast,
        "u_nodes": u,
        "r_nodes": r,
    }


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-el", type=int, default=600)
    ap.add_argument("--R", type=float, default=90.0)
    ap.add_argument("--steps", type=int, default=120)
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    res = solve_fem(n_el=args.n_el, R=args.R, n_steps=args.steps,
                    verbose=args.verbose)
    print(json.dumps({k: res[k] for k in
                      ["a", "R", "n_el", "n_steps", "wall_convergence_mm",
                       "plastic_radius_m", "rp_last_yielded_gp",
                       "max_abs_tau", "res_final", "converged_steps",
                       "n_steps_total"]}, indent=2))
    if args.out:
        np.savez(args.out, rg=res["rg"], sr=res["sr"], st=res["st"],
                 sz=res["sz"], yield_state=res["yield"],
                 r_nodes=res["r_nodes"], u_nodes=res["u_nodes"])
