#!/usr/bin/env python3
"""Convergence studies and independent semi-analytical check for the MCC triaxial test."""
import os, sys, json, time, csv
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mcc_fe


def save_hist(hist, path):
    keys = list(hist[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for row in hist:
            w.writerow(row)


def last(hist):
    return hist[-1]


if __name__ == "__main__":
    outdir = os.path.dirname(os.path.abspath(__file__))
    summary = {}

    runs = [
        ("mesh_1x1", 1, 1, 100, 1.0),
        ("mesh_2x2", 2, 2, 100, 1.0),
        ("mesh_4x4", 4, 4, 100, 1.0),
        ("step_50", 1, 1, 50, 1.0),
        ("step_100", 1, 1, 100, 1.0),
        ("step_200", 1, 1, 200, 1.0),
        ("step_400", 1, 1, 400, 1.0),
        ("long_2_200", 1, 1, 200, 2.0),
    ]
    for name, nr, nz, steps, eps in runs:
        t0 = time.time()
        hist = mcc_fe.run_fe(nr, nz, steps, eps, verbose=False)
        dt = time.time() - t0
        save_hist(hist, os.path.join(outdir, f"hist_{name}.csv"))
        e = last(hist)
        summary[name] = dict(nr=nr, nz=nz, steps=steps, max_eps_a=eps,
                             q=e["q"], eps_v=e["eps_v"], p=e["p"], pc=e["pc"],
                             runtime_s=round(dt, 2))
        print(f"{name:12s} nr={nr} nz={nz} steps={steps} eps={eps:4.2f} "
              f"q={e['q']:.6f} eps_v={e['eps_v']:.8f} p={e['p']:.6f} "
              f"({dt:.2f}s)", flush=True)

    # Independent semi-analytical integration of the triaxial MCC equations
    # along the constant-cell-pressure stress path p = 200 + q/3.
    lam, kap, M = mcc_fe.LAM, mcc_fe.KAP, mcc_fe.MCC_M
    Gfac = mcc_fe.G_FAC
    pr = mcc_fe.P0

    def pc_of_p(p):
        q = 3.0 * (p - pr)
        return p + q * q / (M * M * p)

    def dpc_dp(p):
        # derivative of p + 9(p-200)^2/p for M=1 (general M below)
        q = 3.0 * (p - pr)
        dq = 3.0
        return 1.0 + (2.0 * q * dq * p - q * q) / (M * M * p * p)

    def d_eps_a_dp(p):
        q = 3.0 * (p - pr)
        pc = pc_of_p(p)
        dpc = dpc_dp(p)
        de_v_p = (lam - kap) * dpc / pc
        de_v = kap / p + de_v_p
        two_pc = M * M * (2.0 * p - pc)
        if two_pc < 1e-12:
            de_q_p = 0.0
        else:
            de_q_p = de_v_p * (2.0 * q / two_pc)
        G = Gfac * p / kap
        dq_dp = 3.0
        de_q_e = dq_dp / (3.0 * G)
        return de_v / 3.0 + de_q_e + de_q_p

    def rhs(eps_a, p_arr):
        p = p_arr[0]
        d = d_eps_a_dp(p)
        return [1.0 / d]

    sol = solve_ivp(rhs, [0.0, 2.0], [pr], method="Radau",
                    rtol=1e-10, atol=1e-10, dense_output=True,
                    max_step=0.005)
    eps_grid = np.linspace(0, 2.0, 4001)
    p_ode = sol.sol(eps_grid)[0]
    q_ode = 3.0 * (p_ode - pr)
    ev_ode = np.array([kap * np.log(p / pr) + (lam - kap) * np.log(pc_of_p(p) / pr)
                       for p in p_ode])
    np.savetxt(os.path.join(outdir, "analytic_history.csv"),
               np.column_stack([eps_grid, p_ode, q_ode, ev_ode]),
               delimiter=",", header="eps_a,p,q,eps_v", comments="")

    p_end = p_ode[-1]
    q_end = q_ode[-1]
    ev_end = ev_ode[-1]
    summary["analytic_limit"] = dict(
        q=300.0,
        eps_v=kap * np.log(300.0 / 200.0) + (lam - kap) * np.log(600.0 / 200.0),
        analytical_formula="kappa*ln(300/200)+(lambda*-kappa*)*ln(600/200)")
    summary["ode_at_eps2"] = dict(q=float(q_end), eps_v=float(ev_end),
                                  p=float(p_end))

    # compare FE step_400 history with analytic at matching eps_a
    with open(os.path.join(outdir, "hist_step_400.csv")) as f:
        rows = list(csv.DictReader(f))
    errs = []
    for r in rows:
        ea = float(r["eps_a"])
        qa = float(np.interp(ea, eps_grid, q_ode))
        eva = float(np.interp(ea, eps_grid, ev_ode))
        errs.append((abs(float(r["q"]) - qa) / max(qa, 1e-12),
                     abs(float(r["eps_v"]) - eva) / max(abs(eva), 1e-12)))
    errs = np.array(errs)
    summary["fe_vs_analytic_step400"] = dict(
        max_rel_q_error=float(errs[:, 0].max()),
        max_rel_eps_v_error=float(errs[:, 1].max()))

    with open(os.path.join(outdir, "convergence_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))
