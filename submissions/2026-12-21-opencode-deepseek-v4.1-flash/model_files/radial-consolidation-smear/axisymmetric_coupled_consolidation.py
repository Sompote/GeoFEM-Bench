"""
Axisymmetric coupled Biot consolidation of a vertical drain unit cell with a
smear zone (Hansbo 1981 geometry).

Solver: scikit-fem 12.0.2 + NumPy/SciPy generalised eigen-solution in time.
Units: SI (m, s, Pa, N).
"""
import json
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.linalg import eigh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skfem import MeshQuad, ElementQuad1, ElementQuad2, ElementVector, Basis, BilinearForm

# ----------------------------------------------------------------------------
# Problem parameters
# ----------------------------------------------------------------------------
rw = 0.025        # drain radius [m] (drain diameter 50 mm)
rs = 0.050        # smear-zone radius [m] (smear diameter 100 mm)
R = 0.500         # unit-cell radius [m] (unit-cell diameter 1 m)
H = 10.0          # clay thickness [m]
E = 2000e3        # Young's modulus [Pa]; nu = 0 => E = constrained modulus M
nu = 0.0
G = E / (2.0 * (1.0 + nu))   # shear modulus [Pa]
k_h = 1.0e-9      # undisturbed horizontal permeability [m/s]
k_s = k_h / 3.0   # smear-zone horizontal permeability [m/s]
gamma_w = 9810.0  # unit weight of water [N/m3]
q_load = 50e3     # applied uniform surcharge [Pa]
u0 = q_load       # initial excess pore pressure [Pa]
day = 86400.0

c_h = k_h * E / gamma_w   # 1D/constrained coefficient of consolidation [m2/s]


def make_radial_nodes(n_smear, n_outer, grade=2.5):
    """Graded radial mesh containing rw, rs and R exactly."""
    r1 = np.linspace(rw, rs, n_smear + 1)
    x = np.linspace(0.0, 1.0, n_outer + 1)
    r2 = rs + (R - rs) * np.tanh(grade * x) / np.tanh(grade)
    return np.concatenate([r1, r2[1:]])


def solve_coupled(n_smear=240, n_outer=560, intorder=6):
    """Full 2D axisymmetric Biot u-p FE model on (r,z), one Q2-Q1 element high.

    Displacement: vector Q2 (Taylor-Hood), pore pressure: Q1.
    Mechanical BCs: rigid smooth top plate (uniform u_z via master DOF),
                    fixed smooth base (u_z=0), u_r=0 at r=R, traction-free
                    drain boundary at r=rw.
    Hydraulic BCs: p=0 at r=rw; no flow at r=R, z=0 and z=H (natural).
    Because the problem is z-invariant, one element through H resolves the
    exact linear/constant z-dependence of u_z and p; a radial mesh refinement
    series is used for the convergence check.
    """
    r = make_radial_nodes(n_smear, n_outer)
    z = np.array([0.0, H])
    mesh = MeshQuad.init_tensor(r, z)
    bu = Basis(mesh, ElementVector(ElementQuad2(), dim=2), intorder=intorder)
    bp = Basis(mesh, ElementQuad1(), intorder=intorder)

    @BilinearForm
    def Aform(u, v, w):
        rr = w.x[0]
        eu_rr = u.grad[0, 0]
        eu_tt = u[0] / rr
        eu_zz = u.grad[1, 1]
        eu_rz = u.grad[0, 1] + u.grad[1, 0]
        ev_rr = v.grad[0, 0]
        ev_tt = v[0] / rr
        ev_zz = v.grad[1, 1]
        ev_rz = v.grad[0, 1] + v.grad[1, 0]
        return rr * E * (eu_rr * ev_rr + eu_tt * ev_tt + eu_zz * ev_zz
                         + 0.5 * eu_rz * ev_rz)

    @BilinearForm
    def Qform(p, v, w):
        rr = w.x[0]
        divv = v.grad[0, 0] + v.grad[1, 1] + v[0] / rr
        return rr * p * divv

    @BilinearForm
    def Dform(p, q, w):
        rr = w.x[0]
        k = np.where(rr <= rs, k_s, k_h)
        return rr * (k / gamma_w) * (p.grad[0] * q.grad[0]
                                     + p.grad[1] * q.grad[1])

    @BilinearForm
    def Mform(p, q, w):
        return w.x[0] * p * q

    A = Aform.assemble(bu).tocsr()
    Qc = Qform.assemble(bp, bu).tocsr()   # rows: displacement test; cols: p
    D = Dform.assemble(bp).tocsr()
    M = Mform.assemble(bp).tocsr()

    # ElementVector nodal DOFs are interleaved: component = DOF index % 2.
    xu = bu.doflocs
    comp_u = np.arange(bu.N) % 2
    ru, zu = xu[0], xu[1]
    is_outer_r = np.isclose(ru, R)
    is_bottom_z = np.isclose(zu, 0.0)
    is_top_z = np.isclose(zu, H)

    xp = bp.doflocs
    is_drain = np.isclose(xp[0], rw)

    tied_u = (comp_u == 1) & is_top_z
    dirichlet_u = ((comp_u == 0) & is_outer_r) | ((comp_u == 1) & is_bottom_z)

    map_u = -np.ones(bu.N, dtype=int)
    nfree_u = 0
    for i in range(bu.N):
        if dirichlet_u[i]:
            continue
        if tied_u[i]:
            map_u[i] = -2
        else:
            map_u[i] = nfree_u
            nfree_u += 1
    master_idx = nfree_u
    map_u[tied_u] = master_idx
    n_u = nfree_u + 1

    map_p = -np.ones(bp.N, dtype=int)
    n_p = 0
    for i in range(bp.N):
        if is_drain[i]:
            continue
        map_p[i] = n_p
        n_p += 1

    rows, cols, vals = [], [], []
    for i, m in enumerate(map_u):
        if m >= 0:
            rows.append(i); cols.append(m); vals.append(1.0)
    Ru = sp.csr_matrix((vals, (rows, cols)), shape=(bu.N, n_u))
    rows, cols, vals = [], [], []
    for i, m in enumerate(map_p):
        if m >= 0:
            rows.append(i); cols.append(m); vals.append(1.0)
    Rp = sp.csr_matrix((vals, (rows, cols)), shape=(bp.N, n_p))

    A_r = (Ru.T @ A @ Ru).tocsr()
    Q_r = (Ru.T @ Qc @ Rp).tocsr()
    D_r = (Rp.T @ D @ Rp).tocsr()

    # Eliminate displacements (static equilibrium) -> S p_dot + D p = 0
    # with S = Q_r^T A_r^{-1} Q_r. Solve by generalised eigenmodes:
    # D phi = lambda S phi; p(t) = Phi exp(-lambda t) a.
    lu = splu(A_r.tocsc())
    X = lu.solve(Q_r.toarray())
    S = Q_r.T @ X
    S = 0.5 * (S + S.T)
    Dd = D_r.toarray()
    Dd = 0.5 * (Dd + Dd.T)
    lam, Phi = eigh(Dd, S)

    p_full0 = np.where(is_drain, 0.0, u0)
    p0 = Rp.T @ p_full0
    a = Phi.T @ (S @ p0)

    area_rz = 0.5 * (R ** 2 - rw ** 2) * H
    w_full = np.asarray(M @ np.ones(bp.N)).ravel() / area_rz
    w_p = Rp.T @ w_full
    coeff = (w_p @ Phi) * a

    def mean_p(t):
        return float(np.sum(coeff * np.exp(-lam * t)))

    def U(t):
        return 1.0 - mean_p(t) / u0

    # pressure field at a given time on pressure nodes (full vector)
    def pressure_full(t):
        p_red = Phi @ (a * np.exp(-lam * t))
        return np.asarray(Rp @ p_red).ravel()

    return {
        "n_elements": mesh.nelements,
        "bu_N": bu.N,
        "bp_N": bp.N,
        "lam": lam,
        "coeff": coeff,
        "U": U,
        "mean_p": mean_p,
        "U_5d": U(5 * day),
        "U_20d": U(20 * day),
        "pressure_full": pressure_full,
        "xp": xp,
        "is_drain": is_drain,
        "A": A_r,
    }


def main():
    resolutions = [(15, 35), (30, 70), (60, 140), (120, 280), (240, 560)]
    rows = []
    finest = None
    print("Convergence of the axisymmetric coupled Biot FE model:")
    for ns, no in resolutions:
        res = solve_coupled(ns, no)
        n_el = res["n_elements"]
        rows.append((n_el, res["U_5d"], res["U_20d"], res["lam"][0]))
        print(f"  radial elements={n_el:4d}  U_5d={res['U_5d']:.6f}  "
              f"U_20d={res['U_20d']:.6f}  lambda1={res['lam'][0]:.6e} 1/s")
        finest = res
    with open("output/convergence.csv", "w") as f:
        f.write("radial_elements,U_5d,U_20d,lambda1_per_s\n")
        for row in rows:
            f.write(f"{row[0]},{row[1]:.8f},{row[2]:.8f},{row[3]:.8e}\n")

    U5, U20 = finest["U_5d"], finest["U_20d"]
    print(f"\nFinest mesh: U(5 d) = {U5:.6f}, U(20 d) = {U20:.6f}")
    print(f"Mean excess p at 5 d = {finest['mean_p'](5*day)/1e3:.3f} kPa, "
          f"at 20 d = {finest['mean_p'](20*day)/1e3:.3f} kPa")

    # Time history plot
    tdays = np.linspace(0, 25, 401)
    Uvals = [finest["U"](td * day) for td in tdays]
    # Hansbo (1981) approximate formula for comparison
    n = R / rw
    s = rs / rw
    mu = np.log(n / s) + (k_h / k_s) * np.log(s) - 0.75
    T_h = c_h * tdays * day / (2 * R) ** 2
    U_hansbo = 1.0 - np.exp(-8.0 * T_h / mu)

    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    ax.plot(tdays, Uvals, color="C0", lw=2.0,
            label="Axisymmetric coupled Biot FE (finest mesh)")
    ax.plot(tdays, U_hansbo, color="C1", lw=1.2, ls="--",
            label="Hansbo (1981) approximation")
    ax.plot([5, 20], [U5, U20], "o", color="C0", ms=7, zorder=5)
    for td, Uv in [(5, U5), (20, U20)]:
        ax.annotate(f"{td} d: U = {Uv:.4f}", xy=(td, Uv),
                    xytext=(td + 0.7, Uv - 0.10), fontsize=9,
                    arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Average degree of consolidation, U (-)")
    ax.set_xlim(0, 25)
    ax.set_ylim(0, 1)
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig("output/consolidation_curves.png", dpi=180)
    plt.close(fig)

    # Radial excess pore pressure profiles at z=0 (constant in z)
    xp = finest["xp"]
    z0 = np.isclose(xp[1], 0.0)
    r_nodes = xp[0][z0]
    idx_nodes = np.where(z0)[0]
    order = np.argsort(r_nodes)
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    for td, col in [(5, "C0"), (20, "C1")]:
        pfull = finest["pressure_full"](td * day)
        ax.plot(r_nodes[order], pfull[idx_nodes][order] / 1e3,
                color=col, lw=1.8, label=f"t = {td} d")
    ax.set_xlabel("Radius r (m)")
    ax.set_ylabel("Excess pore pressure (kPa)")
    ax.set_xlim(rw, R)
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig("output/pressure_profiles.png", dpi=180)
    plt.close(fig)

    # Final settlement values under rigid plate
    H_final = q_load * H / E
    print(f"Final settlement = {H_final*1000:.2f} mm")
    print(f"Settlement at 5 d = {U5*H_final*1000:.2f} mm")
    print(f"Settlement at 20 d = {U20*H_final*1000:.2f} mm")

    answer = {
        "task": "radial-consolidation-smear",
        "software": "scikit-fem 12.0.2 (Python 3.11 axisymmetric coupled Biot FEM solver)",
        "quantities": {
            "U_5d": round(float(U5), 5),
            "U_20d": round(float(U20), 5),
        },
    }
    with open("output/answer.json", "w") as f:
        json.dump(answer, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
