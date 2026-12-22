"""
One-dimensional oedometer compression of a normally consolidated clay.
Small-strain Modified Cam-Clay / Soft Soil (PLAXIS-type) model.

Custom 1D P1 finite-element code with an incremental (RK4 sub-stepped)
constitutive integration in (p', q, p_c).  Compression positive.
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------- parameters ---------------------------------
LAM = 0.10      # modified compression index lambda*
KAP = 0.02      # modified swelling index kappa*
M   = 1.2       # critical state line slope (phi' = 30 deg)
NU  = 0.15      # unloading/reloading Poisson's ratio
H   = 0.020     # sample height [m]
SV0 = 100.0     # initial vertical effective stress [kPa]
SV1 = 200.0     # final vertical effective stress [kPa]
PHI = np.deg2rad(30.0)
K0  = 1.0 - np.sin(PHI)     # Jaky K0 for NC clay = 0.5
GRATIO = 3.0*(1.0 - 2.0*NU)/(2.0*(1.0 + NU))   # G/K

def initial_state():
    """Initial K0 state at 100 kPa, lying on the MCC yield surface."""
    sv = SV0
    sh = K0*sv
    p = (sv + 2.0*sh)/3.0
    q = sv - sh
    eta = q/p
    pc = p*(1.0 + eta**2/M**2)          # from F = q^2 + M^2 p (p - pc) = 0
    return np.array([p, q, pc])

def yield_F(state):
    p, q, pc = state
    return q*q + M*M*p*(p - pc)

def rates(state):
    """Rates d(p,q,pc)/d(eps_v) under oedometer constraint d(eps_q)=2/3 d(eps_v).
    Plastic loading on the MCC yield surface (associated flow)."""
    p, q, pc = state
    K = p/KAP
    G = GRATIO*K
    A = M*M*(2.0*p - pc)           # dF/dp' (volumetric plastic flow direction)
    # unknowns [dp, dq, dLambda] for unit increment of eps_v
    Mat = np.array([
        [KAP/p, 0.0, A],
        [0.0, 1.0/(3.0*G), 2.0*q],
        [A, 2.0*q, -M*M*p*pc*A/(LAM - KAP)]
    ])
    rhs = np.array([1.0, 2.0/3.0, 0.0])
    dp, dq, dLam = np.linalg.solve(Mat, rhs)
    dpc = pc*A/(LAM - KAP)*dLam
    return np.array([dp, dq, dpc])

def update_state(state_old, de, nsub=4):
    """Update (p,q,pc) for an axial (volumetric) strain increment de
    (compression positive), with zero lateral strain.  Handles elastic
    unloading if the trial state stays inside the yield surface."""
    p, q, pc = state_old
    if abs(de) < 1e-16:
        return state_old.copy()
    # elastic trial (small increment, tangent at old p')
    K = p/KAP
    G = GRATIO*K
    p_tr = p + K*de
    q_tr = q + 3.0*G*(2.0/3.0)*de
    if de > 0.0 and yield_F((p_tr, q_tr, pc)) <= 0.0:
        return np.array([p_tr, q_tr, pc])
    if de <= 0.0:
        return np.array([p_tr, q_tr, pc])
    # plastic loading: RK4 integration of the rate equations
    st = state_old.copy()
    h = de/nsub
    for _ in range(nsub):
        k1 = rates(st)
        k2 = rates(st + 0.5*h*k1)
        k3 = rates(st + 0.5*h*k2)
        k4 = rates(st + h*k3)
        st = st + (h/6.0)*(k1 + 2*k2 + 2*k3 + k4)
    return st

def sigma_v(state):
    p, q, _ = state
    return p + 2.0*q/3.0

def sigma_h(state):
    p, q, _ = state
    return p - q/3.0

# --------------------------- 1D FE solver ---------------------------------
def solve_fem(n_elem=1, n_steps=100, nsub=4):
    """Small-strain 1D P1 FE column with rigid lateral constraint (oedometer).
    Vertical stress applied as top traction; bottom fixed. Returns top
    settlement, final state, and history."""
    z = np.linspace(0.0, H, n_elem + 1)
    # uniform element lengths
    h = np.diff(z)
    area = 1.0
    ndof = n_elem + 1
    # initial state and zero initial strain per element
    states = [initial_state() for _ in range(n_elem)]
    eps_old = np.zeros(n_elem)
    u = np.zeros(ndof)                     # u positive downward
    sv_hist = [SV0]
    comp_hist = [0.0]
    p_hist, q_hist, pc_hist, k0_hist = [], [], [], []
    st0 = states[0]
    p_hist.append(st0[0]); q_hist.append(st0[1]); pc_hist.append(st0[2])
    k0_hist.append(sigma_h(st0)/sigma_v(st0))

    dsv = (SV1 - SV0)/n_steps
    for step in range(1, n_steps + 1):
        target_sv = SV0 + step*dsv
        # Newton iterations (load control, top traction)
        for it in range(30):
            # assemble internal force and tangent from each element's state
            f_int = np.zeros(ndof)
            Kmat = np.zeros((ndof, ndof))
            for e in range(n_elem):
                # element axial strain = (u_{e+1} - u_e)/h_e
                eps_trial = (u[e+1] - u[e])/h[e]
                de = eps_trial - eps_old[e]
                st_tr = update_state(states[e], de, nsub=nsub)
                sig = sigma_v(st_tr)
                # numerical consistent tangent d sigma / d eps
                deps = 1e-7
                s_p = sigma_v(update_state(states[e], de + deps, nsub=nsub))
                s_m = sigma_v(update_state(states[e], de - deps, nsub=nsub))
                D = (s_p - s_m)/(2.0*deps)
                # P1 element B = [-1/h, 1/h]
                B = np.array([-1.0/h[e], 1.0/h[e]])
                fe = B*sig*h[e]*area
                Ke = np.outer(B, B)*D*h[e]*area
                f_int[e:e+2] += fe
                Kmat[e:e+2, e:e+2] += Ke
            f_ext = np.zeros(ndof)
            f_ext[-1] = target_sv*area  # compression positive downward at top
            R = f_ext - f_int
            R[0] = 0.0                  # bottom node fixed (u_0=0)
            if np.linalg.norm(R) < 1e-10*max(1.0, target_sv):
                break
            # solve K du = R with bottom dof fixed
            Kf = Kmat[1:, 1:]
            Rf = R[1:]
            du = np.linalg.solve(Kf, Rf)
            u[1:] += du
            u[0] = 0.0
        else:
            raise RuntimeError(f"Newton did not converge at step {step}")
        # commit states
        for e in range(n_elem):
            eps_new = (u[e+1] - u[e])/h[e]
            de = eps_new - eps_old[e]
            states[e] = update_state(states[e], de, nsub=nsub)
            eps_old[e] = eps_new
        # record
        sv_hist.append(target_sv)
        comp_hist.append(u[-1]*1000.0)   # settlement mm (u downward positive -> compression)
        stf = states[0]
        p_hist.append(stf[0]); q_hist.append(stf[1]); pc_hist.append(stf[2])
        k0_hist.append(sigma_h(stf)/sigma_v(stf))
        # check stress uniformity/equilibrium
        sigmas = [sigma_v(s) for s in states]
        assert np.max(np.abs(np.array(sigmas) - target_sv)) < 1e-6, (sigmas, target_sv)

    return {
        "compression_mm": float(comp_hist[-1]),
        "top_disp_mm": float(u[-1]*1000.0),
        "final_state": states[0].tolist(),
        "final_sv": float(sigma_v(states[0])),
        "final_sh": float(sigma_h(states[0])),
        "final_K0": float(k0_hist[-1]),
        "final_yield_F": float(yield_F(states[0])),
        "history": {
            "sv": sv_hist, "compression_mm": comp_hist,
            "p": p_hist, "q": q_hist, "pc": pc_hist, "K0": k0_hist
        }
    }

if __name__ == "__main__":
    # mesh convergence (load steps fixed)
    meshes = {}
    for ne in [1, 2, 4, 8, 16]:
        r = solve_fem(n_elem=ne, n_steps=100, nsub=4)
        meshes[ne] = r["compression_mm"]
        print(f"n_elem={ne:2d}: compression = {r['compression_mm']:.8f} mm")
    # time/load-step convergence (mesh fixed)
    steps = {}
    for ns in [20, 50, 100, 200]:
        r = solve_fem(n_elem=4, n_steps=ns, nsub=4)
        steps[ns] = r["compression_mm"]
        print(f"n_steps={ns:3d}: compression = {r['compression_mm']:.8f} mm")
    # reference run
    ref = solve_fem(n_elem=8, n_steps=200, nsub=8)
    print("Reference compression [mm]:", ref["compression_mm"])
    print("Final state p,q,pc:", ref["final_state"])
    print("Final sigma_v, sigma_h, K0:", ref["final_sv"], ref["final_sh"], ref["final_K0"])
    print("Final yield F:", ref["final_yield_F"])

    # plot
    hist = ref["history"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axes[0]
    ax.plot(hist["sv"], hist["compression_mm"], "b-", lw=2)
    ax.set_xlabel("Vertical effective stress $\\sigma_v'$ [kPa]")
    ax.set_ylabel("Compression of 20 mm sample [mm]")
    ax.set_title("Oedometer compression (MCC / Soft Soil)")
    ax.grid(True, alpha=0.3)
    ax.axhline(LAM*np.log(2.0)*20.0, color="k", ls="--", lw=1,
               label=f"$\\lambda^*\\ln 2\\,H$ = {LAM*np.log(2)*20:.3f} mm")
    ax.legend()

    ax = axes[1]
    ax.plot(hist["p"], hist["q"], "r-", lw=2, label="stress path")
    p = np.array(hist["p"]); q = np.array(hist["q"])
    pp = np.linspace(1e-3, max(hist["p"])*1.15, 300)
    # final yield ellipse
    pc = hist["pc"][-1]
    qy = np.sqrt(np.maximum(0.0, M*M*pp*(pc - pp)))
    ax.plot(pp, qy, "k--", lw=1, label="final yield surface")
    ax.plot(pp, M*pp, "k:", lw=1, label="$q=Mp'$ (CSL)")
    ax.set_xlabel("Mean effective stress $p'$ [kPa]")
    ax.set_ylabel("Deviatoric stress $q$ [kPa]")
    ax.set_title("Stress path in $p'$-$q$ plane")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig("output/results.png", dpi=150)

    with open("output/results_summary.json", "w") as f:
        json.dump({
            "mesh_convergence_mm": meshes,
            "step_convergence_mm": steps,
            "reference": {k: v for k, v in ref.items() if k != "history"},
            "initial_state_p_q_pc": initial_state().tolist(),
            "K0": K0,
            "params": {"lambda_star": LAM, "kappa_star": KAP, "M": M,
                       "nu_ur": NU, "H_mm": H*1000,
                       "sv0_kPa": SV0, "sv1_kPa": SV1}
        }, f, indent=2)
