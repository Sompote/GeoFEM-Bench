"""1D coupled Biot/Terzaghi consolidation FEM (u-p mixed formulation).

Problem: 8 m clay layer, double drainage, instantaneous uniform surface load
q0 = 100 kPa, constrained modulus M = 3000 kPa, k = 2e-9 m/s,
gamma_w = 9.81 kN/m3, incompressible water and grains.

Finite element model (linear u and linear p on a uniform 1D mesh):
  xi = x/H in [0,1], U = u/(q0 H/M) (positive upward), P = p/q0,
  tau = t*cv/H^2, cv = k M / gamma_w.
  equilibrium:  K U - G P = f,  f_top = -1
  continuity:   G^T dU/dtau + H P = 0
  BCs: U(0)=0; P(0)=P(1)=0 (both faces drained).
  Initial state: U=0, P=1 (unsaturated excess pore pressure q0).
  Settlement: S = -(q0 H/M) U_top.

The coupled semi-discrete system is reduced exactly by static condensation:
  C dP/dtau + H P = 0,  C = G^T K^{-1} G
and integrated either exactly in time through the generalized eigenproblem
(H, C) or with backward Euler for a time-step convergence study.
A single-field linear diffusion solve in scikit-fem provides an independent
cross-check, and the exact Terzaghi series is evaluated for verification.
"""
import json
import numpy as np
import scipy.linalg as sla
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- parameters
H = 8.0
q0 = 100.0
M = 3000.0
k = 2.0e-9
gammaw = 9.81
cv = k * M / gammaw                 # 6.116208e-7 m2/s
SEC_YEAR = 365.0 * 24.0 * 3600.0
T0 = H**2 / cv                      # 3.3181 years
Sult = q0 * H / M                   # 0.266667 m
TAU_025 = 0.25 * SEC_YEAR / T0      # 0.075344
TAU_1 = 1.0 * SEC_YEAR / T0         # 0.301376

# ---------------------------------------------------------------- FE assembly
def assemble(ne):
    """Assemble dimensionless K, G, H for linear u-p elements on [0,1]."""
    n = ne + 1
    h = 1.0 / ne
    K = np.zeros((n, n)); G = np.zeros((n, n)); Hm = np.zeros((n, n))
    Ke = (1.0 / h) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    Ge = 0.5 * np.array([[-1.0, -1.0], [1.0, 1.0]])
    He = (1.0 / h) * np.array([[1.0, -1.0], [-1.0, 1.0]])
    for e in range(ne):
        ix = [e, e + 1]
        K[np.ix_(ix, ix)] += Ke
        G[np.ix_(ix, ix)] += Ge
        Hm[np.ix_(ix, ix)] += He
    return K, G, Hm

def reduced_system(ne):
    """Condense U out of the coupled u-p system to C P_tau + H P = 0."""
    n = ne + 1
    K, G, Hm = assemble(ne)
    f = np.zeros(n); f[-1] = -1.0
    fu = np.arange(1, n)            # U(0)=0
    fp = np.arange(1, n - 1)        # P(0)=P(1)=0
    Kf = K[np.ix_(fu, fu)]
    Gf = G[np.ix_(fu, fp)]
    Hf = Hm[np.ix_(fp, fp)]
    KinvG = np.linalg.solve(Kf, Gf)
    Kinvf = np.linalg.solve(Kf, f[fu])
    C = Gf.T @ KinvG
    return C, Hf, KinvG, Kinvf, fu, fp

def modal_solution(ne, taus):
    """Exact-in-time solution of the coupled FE semi-discrete system."""
    C, Hf, KinvG, Kinvf, fu, fp = reduced_system(ne)
    n = ne + 1
    evals, evecs = sla.eigh(Hf, C)
    P0 = np.ones(len(fp))
    coeff = evecs.T @ (C @ P0)
    out = []
    for tau in taus:
        Pt = evecs @ (coeff * np.exp(-evals * tau))
        U = np.zeros(n); U[fu] = Kinvf + KinvG @ Pt
        P = np.zeros(n); P[fp] = Pt
        out.append({"S": -U[-1] * Sult, "P": P, "U": U})
    return out, evals

def be_solution(ne, tau_target, nsteps):
    """Backward-Euler solution of the reduced coupled system."""
    C, Hf, KinvG, Kinvf, fu, fp = reduced_system(ne)
    n = ne + 1
    dt = tau_target / nsteps
    A = C / dt + Hf
    lu = sla.lu_factor(A)
    P = np.ones(len(fp))
    for _ in range(nsteps):
        P = sla.lu_solve(lu, (C @ P) / dt)
    U = np.zeros(n); U[fu] = Kinvf + KinvG @ P
    Pfull = np.zeros(n); Pfull[fp] = P
    return -U[-1] * Sult, Pfull[ne // 2] * q0

def exact_terzaghi(tau):
    """Exact Terzaghi solution; tau = cv t / H^2 (total thickness)."""
    Tv = 4.0 * tau
    Uavg = 1.0 - (8.0 / np.pi**2) * sum(
        1.0 / (2*m + 1)**2 * np.exp(-(2*m + 1)**2 * np.pi**2 * Tv / 4.0)
        for m in range(300))
    S = Sult * Uavg
    # excess pore pressure at mid-depth (xi=0.5)
    pmid = (4.0 * q0 / np.pi) * sum(
        (-1)**m / (2*m + 1) * np.exp(-(2*m + 1)**2 * np.pi**2 * Tv / 4.0)
        for m in range(300))
    return S, pmid

def exact_profile(xi, tau):
    """Exact isochrone P(xi,tau) on [0,1], xi measured from base."""
    Tv = 4.0 * tau
    P = np.zeros_like(xi)
    for m in range(100):
        n = 2*m + 1
        P += (4.0 / np.pi) * np.sin(n * np.pi * xi) / n * np.exp(
            -n**2 * np.pi**2 * Tv / 4.0)
    return q0 * P

def skfem_crosscheck(ne, tau):
    """Independent scikit-fem single-field diffusion cross-check."""
    from skfem import MeshLine, Basis, ElementLineP1, asm, BilinearForm
    mesh = MeshLine(np.linspace(0.0, 1.0, ne + 1))
    basis = Basis(mesh, ElementLineP1())
    K = asm(BilinearForm(lambda u, v, w: u.grad[0] * v.grad[0]), basis)
    Mm = asm(BilinearForm(lambda u, v, w: u * v), basis)
    n = basis.N
    fd = np.arange(1, n - 1)
    Kf = K[fd][:, fd]; Mf = Mm[fd][:, fd]
    evals, evecs = sla.eigh(Kf.toarray(), Mf.toarray())
    P0 = np.ones(len(fd))
    coeff = evecs.T @ (Mf @ P0)
    Pt = evecs @ (coeff * np.exp(-evals * tau))
    return Pt[len(fd) // 2] * q0, 1.0 - np.trapezoid(
        np.concatenate([[0.0], Pt, [0.0]]), np.linspace(0, 1, n))

# ---------------------------------------------------------------- main
if __name__ == "__main__":
    lines = []
    def log(s=""):
        print(s); lines.append(s)

    log("=== Terzaghi 1D double-drainage consolidation: coupled u-p FEM ===")
    log(f"cv = {cv:.6e} m2/s, T0 = H^2/cv = {T0/SEC_YEAR:.5f} yr, "
        f"Sult = {Sult:.6f} m")
    log(f"tau(0.25 yr) = {TAU_025:.6f} (Tv = {4*TAU_025:.6f}); "
        f"tau(1 yr) = {TAU_1:.6f} (Tv = {4*TAU_1:.6f})")
    e025 = exact_terzaghi(TAU_025); e1 = exact_terzaghi(TAU_1)
    log(f"Exact series: S(0.25)={e025[0]:.6f} m, S(1)={e1[0]:.6f} m, "
        f"p_mid(0.25)={e025[1]:.4f} kPa")

    log("\nMesh convergence (exact-in-time integration of semi-discrete FE):")
    log("  ne    S(0.25yr)    S(1yr)     p_mid(0.25yr) [kPa]")
    mesh_results = {}
    for ne in [20, 40, 80, 160, 320, 640]:
        sol, _ = modal_solution(ne, [TAU_025, TAU_1])
        S025 = sol[0]["S"]; S1 = sol[1]["S"]
        pmid = sol[0]["P"][ne // 2] * q0
        mesh_results[ne] = (S025, S1, pmid)
        log(f"  {ne:4d}  {S025:.6f}    {S1:.6f}    {pmid:.4f}")

    log("\nBackward-Euler time-step convergence at ne=160:")
    log("  N steps   S(0.25yr)    S(1yr)     p_mid(0.25yr) [kPa]")
    for N in [100, 500, 1000, 2000, 4000]:
        S025, p025 = be_solution(160, TAU_025, N)
        S1, _ = be_solution(160, TAU_1, N)
        log(f"  {N:7d}   {S025:.6f}    {S1:.6f}    {p025:.4f}")

    log("\nIndependent scikit-fem diffusion cross-check (ne=640):")
    pm_sk, I_sk = skfem_crosscheck(640, TAU_025)
    log(f"  p_mid(0.25yr) = {pm_sk:.4f} kPa, S(0.25yr) = {I_sk*Sult:.6f} m")
    pm_sk1, I_sk1 = skfem_crosscheck(640, TAU_1)
    log(f"  S(1yr) = {I_sk1*Sult:.6f} m")

    # Final reported values: finest coupled FE mesh (ne=640, modal time)
    S025, S1, pmid = mesh_results[640]
    log("\nReported FE values (ne=640, coupled u-p, exact modal time):")
    log(f"  settlement_0p25yr = {S025:.6f} m")
    log(f"  settlement_1yr    = {S1:.6f} m")
    log(f"  excess_pore_pressure_mid_0p25yr = {pmid:.4f} kPa")

    with open("output/convergence.txt", "w") as fh:
        fh.write("\n".join(lines) + "\n")

    # ------------------------------------------------------------ plot
    sol640, _ = modal_solution(640, [TAU_025, TAU_1])
    xi_fem = np.linspace(0, 1, 641)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax = axes[0]
    xi_ex = np.linspace(0, 1, 401)
    for tau, lab in [(TAU_025, "t = 0.25 yr"),
                     (TAU_1, "t = 1 yr")]:
        ax.plot(xi_ex, exact_profile(xi_ex, tau) / q0,
                "-", lw=1.8, label=f"Exact, {lab}")
    for k_idx, (tau, lab, col) in enumerate([
            (TAU_025, "t = 0.25 yr", "C0"), (TAU_1, "t = 1 yr", "C1")]):
        P = sol640[k_idx]["P"]
        ax.plot(xi_fem[::20], P[::20] / q0, "o", ms=4, mfc="none",
                color=col, label=f"FEM, {lab}")
    ax.set_xlabel("Normalized height x/H (0 = base, 1 = top)")
    ax.set_ylabel("Excess pore pressure p/q0")
    ax.set_title("Excess pore pressure isochrones")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)
    ax.set_xlim(0, 1); ax.set_ylim(-0.02, 1.03)

    ax = axes[1]
    tau_curve = np.linspace(0.0, TAU_1 * 1.02, 300)
    S_ex = np.array([exact_terzaghi(t)[0] for t in tau_curve])
    ax.plot(tau_curve / TAU_1, S_ex, "-", lw=1.8, label="Exact series")
    t_marks = [TAU_025, TAU_1]
    S_marks = [sol640[0]["S"], sol640[1]["S"]]
    ax.plot([tm / TAU_1 for tm in t_marks], S_marks, "o", ms=6,
            color="C3", label="Coupled u-p FEM (ne=640)")
    ax.set_xlabel("Time t / (1 year)")
    ax.set_ylabel("Surface settlement (m)")
    ax.set_title("Surface settlement history")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig("output/terzaghi_results.png", dpi=160)
    log("\nSaved output/terzaghi_results.png and output/convergence.txt")
