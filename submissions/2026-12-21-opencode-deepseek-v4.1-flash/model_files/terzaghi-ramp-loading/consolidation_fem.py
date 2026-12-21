"""1D coupled Biot consolidation under ramp loading (Terzaghi / Olson benchmark).

Mixed finite-element formulation with displacement w (positive upward) and
excess pore pressure p (positive compression) as independent fields:

    equilibrium:   K w - B p = f(t)
    continuity:    B^T dw/dt + H p = 0

Linear (P1) elements for both fields on a uniform 1D mesh.  Time integration
uses the theta method (theta=0.5, Crank-Nicolson, is used for production;
theta=1.0 backward Euler is kept for comparison).
"""
import json
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# --- Problem parameters -----------------------------------------------------
H = 10.0                  # m, layer thickness, drained top, impermeable base
E_oe = 2000.0             # kPa, constrained modulus (nu = 0)
k = 1.0e-9                # m/s
gamma_w = 9.81            # kN/m3
SEC_PER_YEAR = 365.25 * 86400.0
k_year = k * SEC_PER_YEAR  # m/year
q_max = 100.0             # kPa
t_ramp = 1.0              # year
cv_year = k_year * E_oe / gamma_w  # m2/year
S_final = q_max * H / E_oe         # m


def solve(n=200, dt=0.002, t_end=3.0, t_out=(0.5, 1.0, 3.0), theta=0.5):
    """Solve coupled FE system (theta method; theta=0.5 Crank-Nicolson)."""
    h = H / n
    ndof = 2 * (n + 1)
    # Build full matrices separately for clarity
    Ke = (E_oe / h) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    Be = 0.5 * np.array([[-1.0, -1.0], [1.0, 1.0]])
    He = (k_year / gamma_w / h) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    rows = {k_: [] for k_ in ("K", "B", "H")}
    cols = {k_: [] for k_ in ("K", "B", "H")}
    vals = {k_: [] for k_ in ("K", "B", "H")}
    for e in range(n):
        idx = [e, e + 1]
        for a in range(2):
            for b in range(2):
                rows["K"].append(idx[a]); cols["K"].append(idx[b]); vals["K"].append(Ke[a, b])
                rows["B"].append(idx[a]); cols["B"].append(idx[b]); vals["B"].append(Be[a, b])
                rows["H"].append(idx[a]); cols["H"].append(idx[b]); vals["H"].append(He[a, b])
    K = sp.csr_matrix((vals["K"], (rows["K"], cols["K"])), shape=(n + 1, n + 1))
    B = sp.csr_matrix((vals["B"], (rows["B"], cols["B"])), shape=(n + 1, n + 1))
    Hm = sp.csr_matrix((vals["H"], (rows["H"], cols["H"])), shape=(n + 1, n + 1))

    # Free DOFs: w_0 = 0 (fixed base), p_n = 0 (drained top)
    w_free = np.arange(1, n + 1)
    p_free = np.arange(0, n)

    # Reduced blocks
    Kr = K[w_free][:, w_free].tocsc()
    Br = B[w_free][:, p_free].tocsc()
    Hr = Hm[p_free][:, p_free].tocsc()
    Btr = Br.T.tocsc()

    nw, npd = len(w_free), len(p_free)
    # theta-method system matrix:
    # [[theta K, -theta B],[B^T/dt, theta H]]
    A = sp.bmat([[theta * Kr, -theta * Br],
                 [Btr / dt, theta * Hr]], format="csc")
    lu = spla.splu(A)

    wfull = np.zeros(n + 1)
    pfull = np.zeros(n + 1)
    wf = np.zeros(nw)
    pf = np.zeros(npd)
    nsteps = int(round(t_end / dt))
    out_vals = {}
    for step in range(1, nsteps + 1):
        t = step * dt
        # equilibrium at t_{n+theta}; linear ramp load
        t_theta = (step - 1 + theta) * dt
        q_theta = q_max * min(t_theta / t_ramp, 1.0)
        f = np.zeros(nw)
        f[-1] = -q_theta
        rhs_w = f - (1.0 - theta) * (Kr @ wf) + (1.0 - theta) * (Br @ pf)
        rhs_p = (Btr @ wf) / dt - (1.0 - theta) * (Hr @ pf)
        sol = lu.solve(np.concatenate([rhs_w, rhs_p]))
        wf = sol[:nw]
        pf = sol[nw:]
        wfull[w_free] = wf
        pfull[p_free] = pf
        pfull[n] = 0.0
        # exact output times (within tolerance)
        for to in t_out:
            if abs(t - to) < 0.25 * dt:
                settlement = -wfull[n]
                pint = np.trapezoid(pfull, dx=h)
                settlement_p = (q_max * min(t / t_ramp, 1.0) * H - pint) / E_oe
                out_vals[to] = (settlement, settlement_p)
    return out_vals


def analytic_olson(t, nterms=500):
    """Olson (1977) exact ramp solution via convolution of Terzaghi step solution."""
    c = cv_year / H**2
    m = np.arange(nterms)
    M = (2 * m + 1) * np.pi / 2.0

    def integral_U(a, b):
        # integral_a^b U_step(xi) dxi
        term = (2.0 / M**2) * (np.exp(-M**2 * c * a) - np.exp(-M**2 * c * b)) / (M**2 * c)
        return (b - a) - np.sum(term)

    if t <= t_ramp:
        U_ramp = integral_U(0.0, t) / t_ramp
    else:
        U_ramp = integral_U(t - t_ramp, t) / t_ramp
    return S_final * U_ramp


if __name__ == "__main__":
    print(f"cv = {cv_year:.6f} m2/yr, S_final = {S_final:.4f} m")
    print("\nAnalytic (Olson/Terzaghi convolution):")
    analytic = {t: analytic_olson(t) for t in (0.5, 1.0, 3.0)}
    for t in (0.5, 1.0, 3.0):
        print(f"  t={t:4.1f} yr: s={analytic[t]:.6f} m")

    print("\nMesh convergence (Crank-Nicolson theta=0.5, dt=0.005 yr):")
    for n in (25, 50, 100, 200, 400):
        res = solve(n=n, dt=0.005, theta=0.5)
        vals = [res[t][0] for t in (0.5, 1.0, 3.0)]
        vals_p = [res[t][1] for t in (0.5, 1.0, 3.0)]
        print(f"  n={n:4d}: " + "  ".join(f"{v:.6f}" for v in vals) +
              "  | p-route: " + "  ".join(f"{v:.6f}" for v in vals_p))

    print("\nTime-step convergence (n=200, Crank-Nicolson theta=0.5):")
    for dt in (0.02, 0.01, 0.005, 0.002, 0.001):
        res = solve(n=200, dt=dt, theta=0.5)
        vals = [res[t][0] for t in (0.5, 1.0, 3.0)]
        errs = [abs(vals[i] - analytic[t]) for i, t in enumerate((0.5, 1.0, 3.0))]
        print(f"  dt={dt:.4f} yr: " + "  ".join(f"{v:.6f}" for v in vals) +
              "  | maxerr " + f"{max(errs):.2e}")

    print("\nBackward-Euler comparison (n=200, dt=0.002):")
    res = solve(n=200, dt=0.002, theta=1.0)
    for t in (0.5, 1.0, 3.0):
        print(f"  t={t:4.1f}: FEM={res[t][0]:.6f} analytic={analytic[t]:.6f}")

    # Production run and full time history for plot
    n_prod, dt_prod, theta_prod = 200, 0.002, 0.5
    res = solve(n=n_prod, dt=dt_prod, theta=theta_prod)
    print("\nProduction run (n=200, CN theta=0.5, dt=0.002 yr) vs analytic:")
    for t in (0.5, 1.0, 3.0):
        a = analytic[t]
        f = res[t][0]
        print(f"  t={t:4.1f}: FEM={f:.6f} analytic={a:.6f} abs_err={f-a:+.2e} rel={abs((f-a)/a)*100:.4f}%")

    # time history using same production settings
    times = np.linspace(0.0, 3.0, 121)
    # evaluate by running directly to each t would be slow; get dense output from run
    # (re-run once recording every step)
    dt_plot = 0.002
    n_plot_steps = int(round(3.0 / dt_plot))
    # Use solve internals via recording: simplest call solve with t_out at all
    # step times is memory-heavy; instead record a decimated subset.
    t_out_plot = tuple(np.arange(0.05, 3.0001, 0.05))
    res_plot = solve(n=200, dt=dt_plot, theta=0.5, t_out=t_out_plot)
    t_plot = [0.0] + list(t_out_plot)
    s_plot = [0.0] + [res_plot[t][0] for t in t_out_plot]
    s_ana = [analytic_olson(t) for t in t_plot]
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4.2))
        ax.plot(t_plot, s_plot, "o", ms=3.5, label="Coupled FE (n=200, CN, dt=0.002 yr)")
        ax.plot(t_plot, s_ana, "-", lw=1.3, label="Analytic Olson/Terzaghi convolution")
        ax.axvline(1.0, color="0.6", ls="--", lw=0.8)
        ax.set_xlabel("Time (years)")
        ax.set_ylabel("Surface settlement (m)")
        ax.set_title("Consolidation under linear ramp load (0 to 100 kPa in 1 yr)")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig("output/settlement_curve.png", dpi=150)
        print("\nSaved output/settlement_curve.png")
    except Exception as e:
        print("Plot skipped:", e)

    # save summary JSON for traceability
    solve_summary = {
        "cv_m2_per_yr": cv_year,
        "S_final_m": S_final,
        "analytic_olson": analytic,
        "production_FEM": {str(t): res[t][0] for t in (0.5, 1.0, 3.0)},
    }
    with open("output/fem_summary.json", "w") as fh:
        json.dump(solve_summary, fh, indent=2)
    print("Saved output/fem_summary.json")
