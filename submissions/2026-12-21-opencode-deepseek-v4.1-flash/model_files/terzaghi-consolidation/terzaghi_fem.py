#!/usr/bin/env python3
"""
One-dimensional Terzaghi consolidation of a 10 m clay layer.

Coupled Biot (u-p) finite-element model:
  - primary variables: vertical displacement w (positive downwards) and
    excess pore water pressure p
  - one-dimensional column, z in [0, H], z=0 drained top, z=H impermeable base
  - linear elastic skeleton, nu=0 -> constrained (oedometer) modulus M = E
  - incompressible pore water and solid grains
  - backward-Euler time integration of the mixed semidiscrete system

The code is self-contained and uses only NumPy/SciPy for assembly and sparse
linear algebra.  An analytical Terzaghi series is evaluated independently for
verification (not used as input to the FE solve).
"""
import json
import os
import time as walltime
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------
# Problem parameters (units: kPa, m, s)
# ----------------------------------------------------------------------------
H = 10.0             # layer thickness [m]
E = 2000.0           # Young's modulus [kPa]
nu = 0.0             # Poisson's ratio
M = E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))  # constrained modulus [kPa]
k = 1.0e-9           # hydraulic conductivity [m/s]
gamma_w = 9.81       # unit weight of water [kN/m3 = kPa/m]
q0 = 100.0           # applied uniform surface pressure [kPa]
cv = k * M / gamma_w # coefficient of consolidation [m2/s]
SEC_PER_YEAR = 365.25 * 24.0 * 3600.0
s_inf = q0 * H / M   # ultimate 1-D settlement [m]

OUT = os.path.dirname(os.path.abspath(__file__))


# ----------------------------------------------------------------------------
# Analytical Terzaghi solution (verification only)
# ----------------------------------------------------------------------------
def analytical_U(Tv, nterms=20000):
    """Average degree of consolidation."""
    m = np.arange(nterms)
    Mm = (2 * m + 1) * np.pi / 2.0
    return 1.0 - np.sum(2.0 / Mm**2 * np.exp(-Mm**2 * Tv))


def analytical_u(z, t, nterms=200):
    """Excess pore pressure profile u(z,t) [kPa], z measured from drained top."""
    Tv = cv * t / H**2
    z = np.asarray(z, dtype=float)
    m = np.arange(nterms)[:, None]
    Mm = (2 * m + 1) * np.pi / 2.0
    terms = (4.0 * q0 / ((2 * m + 1) * np.pi)
             * np.sin(Mm * z[None, :] / H)
             * np.exp(-Mm**2 * Tv))
    return terms.sum(axis=0)


def analytical_settlement(t):
    return s_inf * analytical_U(cv * t / H**2)


def analytical_u_base(t):
    return float(analytical_u(np.array([H]), t)[0])


# ----------------------------------------------------------------------------
# 1-D P1-P1 coupled Biot FEM
# ----------------------------------------------------------------------------
def assemble_p1(ne, h):
    """Assemble element matrices for P1 displacement and P1 pressure.

    DOF ordering is external; this returns dense-unit local assembly on the
    ne+1 nodes for the four blocks:
      Kww : int M w_z v_z dz
      Kwp : -int p v_z dz
      Apw : int phi w_z dz  (= -Kwp^T)
      Cpp : int (k/gamma_w) p_z phi_z dz
    """
    n = ne + 1
    # Local 2x2 matrices for an element of length h
    Kww_e = (M / h) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    Kwp_e = 0.5 * np.array([[1.0, 1.0], [-1.0, -1.0]])
    Apw_e = 0.5 * np.array([[-1.0, 1.0], [-1.0, 1.0]])
    Cpp_e = (k / gamma_w / h) * np.array([[1.0, -1.0], [-1.0, 1.0]])

    blocks = {"Kww": [], "Kwp": [], "Apw": [], "Cpp": []}
    loc = np.array([[0, 1], [0, 1]])
    for name, mat in (("Kww", Kww_e), ("Kwp", Kwp_e),
                      ("Apw", Apw_e), ("Cpp", Cpp_e)):
        blocks[name] = mat

    mats = {}
    for name, mat in blocks.items():
        rows = np.repeat(np.arange(ne), 4)
        # element node pairs
        e = np.arange(ne)
        ii = np.tile(np.array([0, 0, 1, 1]), ne)
        jj = np.tile(np.array([0, 1, 0, 1]), ne)
        rows = (e[:, None] + ii.reshape(ne, 4)).ravel()
        cols = (e[:, None] + jj.reshape(ne, 4)).ravel()
        vals = np.tile(mat.ravel(), ne)
        mats[name] = sparse.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    return mats


def solve_fem(ne, dt_yr, tmax_yr=10.0, record_times=None, profile_times=None,
              record_history=False):
    """Solve the coupled Biot problem with backward Euler.

    Returns a dict with target quantities and optional history/profiles.
    """
    h = H / ne
    dt = dt_yr * SEC_PER_YEAR
    nsteps = int(round(tmax_yr / dt_yr))
    mats = assemble_p1(ne, h)
    Kww, Kwp, Apw, Cpp = mats["Kww"], mats["Kwp"], mats["Apw"], mats["Cpp"]
    z = np.linspace(0.0, H, ne + 1)

    # Essential BCs: w(H)=0 at base node n-1; p(0)=0 at top node 0.
    w_unk = np.arange(0, ne)       # top to node ne-1 (base fixed)
    p_unk = np.arange(1, ne + 1)   # nodes 1..ne (top pressure fixed)
    nw = len(w_unk)
    npd = len(p_unk)

    A11 = Kww[w_unk][:, w_unk]
    A12 = Kwp[w_unk][:, p_unk]
    A21 = Apw[p_unk][:, w_unk]
    A22 = Cpp[p_unk][:, p_unk]

    # Monolithic backward-Euler system:
    # [ A11   A12        ] [w^{n+1}]   [ f              ]
    # [ A21/dt A22       ] [p^{n+1}] = [ A21 w^n / dt   ]
    system = sparse.bmat([[A11, A12], [A21 / dt, A22]], format="csc")
    lu = splu(system)

    f = np.zeros(nw)
    f[0] = q0  # surface pressure at top node (z=0)

    w = np.zeros(nw)  # initial undrained state: no settlement, p ~ q0
    p = np.zeros(npd)
    p_full = np.zeros(ne + 1)

    if record_times is None:
        record_times = {}
    target_step = {}
    for label, t_yr in record_times.items():
        step = int(round(t_yr / dt_yr))
        target_step[step] = label

    profile_steps = {}
    if profile_times:
        for t_yr in profile_times:
            profile_steps[int(round(t_yr / dt_yr))] = t_yr

    results = {}
    profiles = {}
    hist_t = []
    hist_s = []
    hist_ubase = []
    rhs = np.zeros(nw + npd)
    rhs[:nw] = f

    for step in range(1, nsteps + 1):
        rhs[nw:] = (A21 @ w) / dt
        sol = lu.solve(rhs)
        w = sol[:nw]
        p = sol[nw:]
        if step in target_step or step in profile_steps or (record_history and step % 10 == 0):
            p_full[:] = 0.0
            p_full[p_unk] = p
        if step in target_step:
            results[target_step[step]] = {
                "settlement": float(w[0]),
                "u_base": float(p_full[ne]),
            }
        if step in profile_steps:
            t_yr = profile_steps[step]
            profiles[t_yr] = {
                "z": z.copy(),
                "u": p_full.copy(),
                "w_top": float(w[0]),
            }
        if record_history and (step % 10 == 0 or step == nsteps):
            hist_t.append(step * dt_yr)
            hist_s.append(float(w[0]))
            hist_ubase.append(float(p_full[ne]))

    out = {"results": results, "profiles": profiles}
    if record_history:
        out["history"] = {
            "t_yr": np.array(hist_t),
            "settlement": np.array(hist_s),
            "u_base": np.array(hist_ubase),
        }
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    print("Parameters:")
    print(f"  H={H} m, E={E} kPa, nu={nu}, M={M} kPa")
    print(f"  k={k:.3e} m/s, gamma_w={gamma_w} kN/m3, q0={q0} kPa")
    print(f"  cv={cv:.6e} m2/s, s_inf={s_inf:.6f} m")

    target_times = {"0.5yr": 0.5, "2yr": 2.0, "10yr": 10.0}

    # ------------------------------------------------------------------
    # Convergence study: mesh and time step
    # ------------------------------------------------------------------
    convergence = []
    # fixed fine time step, vary mesh
    for ne in [25, 50, 100, 200, 400]:
        t0 = walltime.time()
        res = solve_fem(ne, 0.001, record_times=target_times)["results"]
        row = {"study": "mesh", "ne": ne, "h_m": H / ne,
               "dt_yr": 0.001, "runtime_s": walltime.time() - t0}
        for label in target_times:
            row[f"s_{label}"] = res[label]["settlement"]
            row[f"u_{label}"] = res[label]["u_base"]
        convergence.append(row)
        print(f"mesh ne={ne:4d}: s0.5={row['s_0.5yr']:.7f}, "
              f"s2={row['s_2yr']:.7f}, s10={row['s_10yr']:.7f}, "
              f"ub2={row['u_2yr']:.5f}")

    # fixed mesh, vary time step
    for dt_yr in [0.01, 0.005, 0.0025, 0.001, 0.0005]:
        t0 = walltime.time()
        res = solve_fem(200, dt_yr, record_times=target_times)["results"]
        row = {"study": "time", "ne": 200, "h_m": H / 200,
               "dt_yr": dt_yr, "runtime_s": walltime.time() - t0}
        for label in target_times:
            row[f"s_{label}"] = res[label]["settlement"]
            row[f"u_{label}"] = res[label]["u_base"]
        convergence.append(row)
        print(f"dt={dt_yr:7.4f} yr: s0.5={row['s_0.5yr']:.7f}, "
              f"s2={row['s_2yr']:.7f}, s10={row['s_10yr']:.7f}, "
              f"ub2={row['u_2yr']:.5f}")

    # ------------------------------------------------------------------
    # Production run: finest mesh and time step, with history/profiles
    # ------------------------------------------------------------------
    ne_prod = 400
    dt_prod = 0.0001  # yr (100000 steps to 10 yr)
    t0 = walltime.time()
    prod = solve_fem(ne_prod, dt_prod, record_times=target_times,
                     profile_times=[0.5, 2.0, 10.0], record_history=True)
    prod_runtime = walltime.time() - t0
    results = prod["results"]
    print(f"Production ne={ne_prod}, dt={dt_prod} yr, runtime={prod_runtime:.2f} s")
    for label in target_times:
        print(f"  {label}: settlement={results[label]['settlement']:.8f} m, "
              f"u_base={results[label]['u_base']:.6f} kPa")

    # Analytical verification values
    analytical = {}
    for label, t_yr in target_times.items():
        analytical[label] = {
            "settlement": float(analytical_settlement(t_yr * SEC_PER_YEAR)),
            "u_base": analytical_u_base(t_yr * SEC_PER_YEAR),
        }
    print("Analytical verification:")
    for label in target_times:
        print(f"  {label}: settlement={analytical[label]['settlement']:.8f} m, "
              f"u_base={analytical[label]['u_base']:.6f} kPa")

    # Save numerical outputs
    summary = {
        "parameters": {
            "H_m": H, "E_kPa": E, "nu": nu, "M_kPa": M, "k_m_per_s": k,
            "gamma_w_kN_per_m3": gamma_w, "q0_kPa": q0, "cv_m2_per_s": cv,
            "s_inf_m": s_inf, "seconds_per_year": SEC_PER_YEAR,
        },
        "production_run": {"ne": ne_prod, "dt_yr": dt_prod,
                           "runtime_s": prod_runtime},
        "fem_results": results,
        "analytical_verification": analytical,
        "convergence": convergence,
    }
    with open(os.path.join(OUT, "fem_results.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    # CSV convergence table
    keys = ["study", "ne", "h_m", "dt_yr", "s_0.5yr", "s_2yr", "s_10yr",
            "u_0.5yr", "u_2yr", "u_10yr", "runtime_s"]
    with open(os.path.join(OUT, "convergence.csv"), "w") as fh:
        fh.write(",".join(keys) + "\n")
        for row in convergence:
            fh.write(",".join(str(row[k]) for k in keys) + "\n")

    # ------------------------------------------------------------------
    # Plots
    # ------------------------------------------------------------------
    # 1) Settlement and base excess pore pressure vs time (FE + analytical)
    hist = prod["history"]
    t_hist = hist["t_yr"]
    # analytical curves on a dense log-spaced time grid
    tt = np.logspace(-2, np.log10(10.0), 500)
    s_anal = np.array([analytical_settlement(t * SEC_PER_YEAR) for t in tt])
    ub_anal = np.array([analytical_u_base(t * SEC_PER_YEAR) for t in tt])

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.0))
    ax = axes[0]
    ax.semilogx(tt, s_anal, "k-", lw=2, label="Terzaghi analytical")
    ax.semilogx(t_hist[::max(1, len(t_hist)//1500)],
                hist["settlement"][::max(1, len(hist["settlement"])//1500)],
                "o", ms=3, mfc="none", color="tab:blue", label="FE (ne=400, dt=0.0001 yr)")
    for label, t_yr in target_times.items():
        ax.plot(t_yr, results[label]["settlement"], "s", color="tab:red", ms=5)
    ax.set_xlabel("Time (years)")
    ax.set_ylabel("Surface settlement (m)")
    ax.set_title("Settlement versus time")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.semilogx(tt, ub_anal, "k-", lw=2, label="Terzaghi analytical")
    ax.semilogx(t_hist[::max(1, len(t_hist)//1500)],
                hist["u_base"][::max(1, len(hist["u_base"])//1500)],
                "o", ms=3, mfc="none", color="tab:blue", label="FE (ne=400, dt=0.0001 yr)")
    for label, t_yr in target_times.items():
        ax.plot(t_yr, results[label]["u_base"], "s", color="tab:red", ms=5)
    ax.set_xlabel("Time (years)")
    ax.set_ylabel("Excess pore pressure at base (kPa)")
    ax.set_title("Base excess pore pressure versus time")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "settlement_pressure_vs_time.png"), dpi=160)
    plt.close(fig)

    # 2) Excess pore pressure profiles at target times
    fig, ax = plt.subplots(figsize=(5.0, 5.0))
    colors = {0.5: "tab:blue", 2.0: "tab:orange", 10.0: "tab:green"}
    for t_yr in [0.5, 2.0, 10.0]:
        prof = prod["profiles"][t_yr]
        z = prof["z"]
        ax.plot(prof["u"], z / H, "o", ms=3, mfc="none",
                color=colors[t_yr], label=f"FE t={t_yr:g} yr")
        z_dense = np.linspace(0, H, 201)
        u_exact = analytical_u(z_dense, t_yr * SEC_PER_YEAR)
        ax.plot(u_exact, z_dense / H, "-", color=colors[t_yr], lw=1.5)
    ax.set_xlabel("Excess pore pressure (kPa)")
    ax.set_ylabel("z / H (0 = drained top, 1 = impermeable base)")
    ax.set_title("Excess pore pressure profiles (lines = analytical)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "pore_pressure_profiles.png"), dpi=160)
    plt.close(fig)

    print("Wrote fem_results.json, convergence.csv and plots in", OUT)


if __name__ == "__main__":
    main()
