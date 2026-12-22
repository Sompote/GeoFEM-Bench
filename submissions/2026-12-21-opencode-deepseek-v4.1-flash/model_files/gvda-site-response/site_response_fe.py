#!/usr/bin/env python3
"""1D finite-element site response of the GVDA soil column.

Linear elastic shear column (0-50 m, 51 layers from data/profile.json),
fixed (rigid) base at 50 m with the recorded borehole (within) acceleration
prescribed as a rigid-base acceleration, traction-free surface at 0 m.
Rayleigh damping 2 % at 1.64 and 8.2 Hz.
Time integration with Newmark average acceleration (gamma=1/2, beta=1/4).
"""
import json
import sys
import numpy as np
from scipy.linalg import eigh, cholesky_banded, cho_solve_banded

G0 = 9.81  # m/s^2


def load_profile(path="data/profile.json"):
    with open(path) as f:
        p = json.load(f)
    layers = []
    for l in p["layers"]:
        layers.append(dict(top=l["top_m"], h=l["thickness_m"], vs=l["vs"],
                           gam=l["unit_weight_kn_m3"]))
    return layers


def build_mesh(layers, hmax):
    """Build 1D nodes/elements conforming to layer boundaries.

    Returns element arrays: thickness, vs, rho, and node coordinates z (0 surface -> H base).
    Each layer is divided into ceil(h/hmax) equal elements.
    """
    elems = []
    for l in layers:
        n = max(1, int(np.ceil(l["h"] / hmax - 1e-9)))
        for j in range(n):
            elems.append((l["h"] / n, l["vs"], l["gam"]))
    z = [0.0]
    for h, vs, gam in elems:
        z.append(z[-1] + h)
    return elems, np.array(z)


def assemble(elems):
    """Assemble free-free (base-fixed) K, M for linear 1D elements.

    Node 0 is surface, node N is base (fixed). Free DOFs are nodes 0..N-1.
    """
    N = len(elems)  # number of elements; nodes 0..N, node N fixed
    K = np.zeros((N, N))
    M = np.zeros((N, N))
    for e, (h, vs, gam) in enumerate(elems):
        rho = gam * 1000.0 / G0  # kg/m3
        G = rho * vs * vs
        ke = G / h * np.array([[1.0, -1.0], [-1.0, 1.0]])
        me = rho * h / 6.0 * np.array([[2.0, 1.0], [1.0, 2.0]])
        dofs = [e, e + 1]
        for i, di in enumerate(dofs):
            if di < N:
                for j, dj in enumerate(dofs):
                    if dj < N:
                        K[di, dj] += ke[i, j]
                        M[di, dj] += me[i, j]
    return K, M


def rayleigh_coeffs(f1, f2, zeta):
    A = np.array([[1.0 / (4.0 * np.pi * f1), np.pi * f1],
                  [1.0 / (4.0 * np.pi * f2), np.pi * f2]])
    alpha, beta = np.linalg.solve(A, np.array([zeta, zeta]))
    return alpha, beta


def newmark(K, M, C, ag, dt, gamma=0.5, beta=0.25):
    """Solve M u_rel'' + C u_rel' + K u_rel = -M 1 ag(t).

    ag: base acceleration (m/s2), length nt, applied at t_n = n*dt.
    Returns absolute acceleration at every free node (nt, N), and relative
    displacement/velocity histories if desired.
    """
    nt = len(ag)
    N = K.shape[0]
    ones = np.ones(N)

    # banded storage (upper form) for K_eff (symmetric tridiagonal)
    a0 = 1.0 / (beta * dt * dt)
    a1 = gamma / (beta * dt)
    a2 = 1.0 / (beta * dt)
    a3 = 1.0 / (2.0 * beta) - 1.0
    a4 = gamma / beta - 1.0
    a5 = dt * (gamma / (2.0 * beta) - 1.0)
    a6 = dt * (1.0 - gamma)
    a7 = dt * gamma

    Keff = K + a0 * M + a1 * C
    # upper banded form: ab[0, j] = A[j-1, j] (j>=1), ab[1, j] = A[j, j]
    ab = np.zeros((2, N))
    ab[0, 1:] = np.diag(Keff, 1)
    ab[1, :] = np.diag(Keff)
    cf = cholesky_banded(ab, lower=False)

    u = np.zeros(N)
    v = np.zeros(N)
    # initial relative acceleration satisfies equilibrium at t=0
    acc = -ag[0] * ones
    abs_acc = np.zeros((nt, N))
    abs_acc[0] = acc + ag[0]

    # precompute combinations
    Minv_comb_const = None
    for n in range(nt - 1):
        p = -M @ (ones * ag[n + 1])
        rhs = (p + M @ (a0 * u + a2 * v + a3 * acc)
               + C @ (a1 * u + a4 * v + a5 * acc))
        u_new = cho_solve_banded((cf, False), rhs)
        acc_new = a0 * (u_new - u) - a2 * v - a3 * acc
        v_new = v + a6 * acc + a7 * acc_new
        u, v, acc = u_new, v_new, acc_new
        abs_acc[n + 1] = acc + ag[n + 1]
    return abs_acc


def run_case(elems, ag, dt, f1=1.64, f2=8.2, zeta=0.02):
    K, M = assemble(elems)
    alpha, beta = rayleigh_coeffs(f1, f2, zeta)
    C = alpha * M + beta * K
    abs_acc = newmark(K, M, C, ag, dt)
    return abs_acc, K, M, alpha, beta


def main():
    out_prefix = sys.argv[1] if len(sys.argv) > 1 else "output"
    hmax = float(sys.argv[2]) if len(sys.argv) > 2 else 0.25
    layers = load_profile()
    elems, z = build_mesh(layers, hmax)
    N = len(elems)
    print(f"mesh: {N} elements, base depth {z[-1]:.3f} m, hmax={hmax}")

    K, M = assemble(elems)
    lam, vec = eigh(K, M)
    f = np.sqrt(np.maximum(lam, 0)) / (2 * np.pi)
    print("first 10 natural frequencies (Hz):", np.round(f[:10], 3))

    alpha, beta = rayleigh_coeffs(1.64, 8.2, 0.02)
    print(f"Rayleigh alpha={alpha:.6f} rad/s, beta={beta:.8f} s; "
          f"zeta(1.64)={alpha/(4*np.pi*1.64)+beta*np.pi*1.64:.4f}, "
          f"zeta(8.2)={alpha/(4*np.pi*8.2)+beta*np.pi*8.2:.4f}")

    results = {}
    for comp in ["E", "N"]:
        a_g = np.loadtxt(f"data/gvda2016_d050m_{comp}_22-47s.txt")
        dt = 0.005
        abs_acc, K, M, alpha, beta = run_case(elems, a_g * G0, dt)
        surf_g = abs_acc[:, 0] / G0
        pga = float(np.max(np.abs(surf_g)))
        results[comp] = dict(pga=pga, surf_g=surf_g, pga_in=float(np.max(np.abs(a_g))))
        print(f"{comp}: input PGA={np.max(np.abs(a_g)):.6f} g, "
              f"surface PGA={pga:.6f} g, ratio={pga/np.max(np.abs(a_g)):.3f}")

    np.savez(f"{out_prefix}/site_response_h{hmax}.npz",
             z=z, E=results["E"]["surf_g"], N=results["N"]["surf_g"],
             pga_E=results["E"]["pga"], pga_N=results["N"]["pga"])
    print("saved", f"{out_prefix}/site_response_h{hmax}.npz")


if __name__ == "__main__":
    main()
