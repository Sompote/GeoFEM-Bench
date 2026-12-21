#!/usr/bin/env python3
"""Quadratic (3-node) axisymmetric small-strain elastoplastic FEM for the
circular tunnel in undrained Tresca clay.  Same formulation as tunnel_fem.py
but with quadratic radial displacement interpolation, 3-point Gauss
integration, and consistent elastoplastic tangent (with tiny deviatoric
regularisation alpha=0.02 to avoid a singular rank-1 tangent while the
residual is always evaluated with the exact Tresca return map).
"""
import json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def make_mesh(a, R, n, beta=4.0):
    s = np.linspace(0.0, 1.0, n + 1)
    if beta <= 1e-9:
        t = s
    else:
        t = (np.exp(beta * s) - 1.0) / (np.exp(beta) - 1.0)
    return a + (R - a) * t


def solve_fem_quad(a=3.0, R=90.0, n_el=300, n_steps=100,
                   p0=250.0, p_final=100.0, cu=60.0, G=6000.0, nu=0.49,
                   tol=1e-9, maxit=40, verbose=False, alpha=0.02,
                   beta=4.0):
    lam = 2.0 * G * nu / (1.0 - 2.0 * nu)
    C = np.array([[lam + 2.0 * G, lam],
                  [lam, lam + 2.0 * G]])

    re = make_mesh(a, R, n_el, beta=beta)
    r_nodes = np.zeros(2 * n_el + 1)
    r_nodes[0::2] = re
    r_nodes[1::2] = 0.5 * (re[:-1] + re[1:])
    n_nodes = len(r_nodes)

    # 3-point Gauss
    xi_gp = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)])
    w_gp = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])

    el_data = []
    for e in range(n_el):
        r1, r2 = re[e], re[e + 1]
        he = r2 - r1
        rg = 0.5 * (r1 + r2) + 0.5 * he * xi_gp
        wg = 0.5 * he * w_gp
        B = np.zeros((3, 2, 3))  # [gp, component, local node]
        for g in range(3):
            xi = xi_gp[g]
            N = np.array([0.5 * xi * (xi - 1.0),
                          1.0 - xi * xi,
                          0.5 * xi * (xi + 1.0)])
            dNdr = np.array([xi - 0.5, -2.0 * xi, xi + 0.5]) * (2.0 / he)
            B[g, 0, :] = dNdr
            B[g, 1, :] = N / rg[g]
        el_data.append((e, r1, r2, rg, wg, B))

    n_gp = 3 * n_el
    ep_r = np.zeros(n_gp)
    ep_t = np.zeros(n_gp)
    u = np.zeros(n_nodes)

    def assemble(u_vec, ep_state, update=False):
        rows, cols, vals = [], [], []
        F = np.zeros(n_nodes)
        new_ep_r = ep_state[0].copy() if update else None
        new_ep_t = ep_state[1].copy() if update else None
        stress_out = np.zeros((n_gp, 3))
        yield_state = np.zeros(n_gp, dtype=bool)
        lpG = lam + G
        Cs_pl = np.array([[lpG + alpha * G, lpG - alpha * G],
                          [lpG - alpha * G, lpG + alpha * G]])
        for e, r1, r2, rg, wg, B in el_data:
            dofs = np.array([2 * e, 2 * e + 1, 2 * e + 2])
            ue = u_vec[dofs]
            for g in range(3):
                idx = 3 * e + g
                eps = B[g] @ ue
                ee = np.array([eps[0] - ep_state[0][idx],
                               eps[1] - ep_state[1][idx]])
                sig_tr = C @ ee - p0
                sr_tr, st_tr = sig_tr
                m_tr = 0.5 * (sr_tr + st_tr)
                tau_tr = 0.5 * (sr_tr - st_tr)
                if abs(tau_tr) <= cu + 1e-12:
                    sr, st = sr_tr, st_tr
                    ep_r_new, ep_t_new = ep_state[0][idx], ep_state[1][idx]
                    plastic = False
                    Cs = C
                else:
                    sgn = np.sign(tau_tr)
                    dlam = (abs(tau_tr) - cu) / (2.0 * G)
                    ep_r_new = ep_state[0][idx] + sgn * dlam
                    ep_t_new = ep_state[1][idx] - sgn * dlam
                    sr = m_tr + sgn * cu
                    st = m_tr - sgn * cu
                    plastic = True
                    Cs = Cs_pl
                epsv_e = (eps[0] - ep_r_new) + (eps[1] - ep_t_new)
                sz = -p0 + lam * epsv_e
                stress_out[idx] = [sr, st, sz]
                yield_state[idx] = plastic
                if update:
                    new_ep_r[idx] = ep_r_new
                    new_ep_t[idx] = ep_t_new
                w = wg[g] * rg[g]
                Bg = B[g]
                sig_g = np.array([sr, st])
                F[dofs] += Bg.T @ sig_g * w
                K_loc = Bg.T @ Cs @ Bg * w
                for i in range(3):
                    for j in range(3):
                        rows.append(dofs[i]); cols.append(dofs[j])
                        vals.append(K_loc[i, j])
        K = sp.coo_matrix((vals, (rows, cols)),
                          shape=(n_nodes, n_nodes)).tocsr()
        return F, K, stress_out, yield_state, (
            (new_ep_r, new_ep_t) if update else None)

    p_vals = np.linspace(p0, p_final, n_steps + 1)[1:]
    converged = 0
    for istep, p in enumerate(p_vals):
        f_ext = np.zeros(n_nodes)
        f_ext[0] += a * p
        f_ext[-1] += -R * p0
        for it in range(maxit):
            F, K, stress_out, yld, _ = assemble(u, (ep_r, ep_t), update=False)
            res = F - f_ext
            if np.linalg.norm(res) < tol * max(1.0, np.linalg.norm(f_ext)):
                break
            du = spla.spsolve(K, -res)
            u = u + du
            if np.linalg.norm(du) < 1e-13 * max(1.0, np.linalg.norm(u)):
                break
        F, K, stress_out, yld, new_state = assemble(u, (ep_r, ep_t),
                                                   update=True)
        ep_r, ep_t = new_state
        # a couple of residual-correction Newton iterations with updated state
        for it2 in range(maxit):
            F, K, stress_out, yld, _ = assemble(u, (ep_r, ep_t), update=False)
            res = F - f_ext
            if np.linalg.norm(res) < tol * max(1.0, np.linalg.norm(f_ext)):
                break
            du = spla.spsolve(K, -res)
            u = u + du
            F, K, stress_out, yld, new_state = assemble(u, (ep_r, ep_t),
                                                       update=True)
            ep_r, ep_t = new_state
        F, K, stress_out, yld, _ = assemble(u, (ep_r, ep_t), update=False)
        resn = np.linalg.norm(F - f_ext)
        if resn < 1e-6 * max(1.0, np.linalg.norm(f_ext)):
            converged += 1
        if verbose:
            print(f"step {istep+1}/{len(p_vals)} p={p:.3f} res={resn:.3e} "
                  f"u(a)={u[0]*1000:.4f} mm")

    F, K, stress_out, yld, _ = assemble(u, (ep_r, ep_t), update=False)
    res_final = np.linalg.norm(F - f_ext)
    rg_all = np.zeros(n_gp)
    for e, r1, r2, rg, wg, B in el_data:
        for g in range(3):
            rg_all[3 * e + g] = rg[g]
    tau = 0.5 * (stress_out[:, 0] - stress_out[:, 1])
    plast = np.abs(tau) >= cu * (1.0 - 1e-6)
    rp_gp = rg_all[plast].max() if np.any(plast) else a
    # interpolate |tau|=cu crossing in the radial profile (sorted)
    order = np.argsort(rg_all)
    rr = rg_all[order]
    tt = np.abs(tau[order])
    rp_interp = rp_gp
    for k in range(len(rr) - 1):
        if tt[k] >= cu - 1e-7 and tt[k + 1] < cu - 1e-7:
            frac = (tt[k] - cu) / (tt[k] - tt[k + 1]) if abs(tt[k] - tt[k + 1]) > 1e-12 else 0.0
            rp_interp = rr[k] + frac * (rr[k + 1] - rr[k])
            break
    return {
        "a": a, "R": R, "n_el": n_el, "n_steps": n_steps,
        "wall_convergence_mm": -u[0] * 1000.0,
        "plastic_radius_m": rp_interp,
        "rp_last_yielded_gp": rp_gp,
        "max_abs_tau": float(np.max(np.abs(tau))),
        "res_final": res_final,
        "converged_steps": converged,
        "n_steps_total": len(p_vals),
        "rg": rg_all, "sr": stress_out[:, 0], "st": stress_out[:, 1],
        "sz": stress_out[:, 2], "yield_state": plast,
        "r_nodes": r_nodes, "u_nodes": u,
    }


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-el", type=int, default=300)
    ap.add_argument("--R", type=float, default=90.0)
    ap.add_argument("--steps", type=int, default=100)
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--save", default=None)
    args = ap.parse_args()
    r = solve_fem_quad(n_el=args.n_el, R=args.R, n_steps=args.steps,
                       verbose=args.verbose)
    print(json.dumps({k: float(r[k]) for k in
                      ["wall_convergence_mm", "plastic_radius_m",
                       "rp_last_yielded_gp", "max_abs_tau", "res_final",
                       "converged_steps", "n_steps_total"]}, indent=2))
    if args.save:
        np.savez(args.save, rg=r["rg"], sr=r["sr"], st=r["st"], sz=r["sz"],
                 yield_state=r["yield_state"], r_nodes=r["r_nodes"],
                 u_nodes=r["u_nodes"],
                 wall_convergence_mm=r["wall_convergence_mm"],
                 plastic_radius_m=r["plastic_radius_m"])
