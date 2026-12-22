#!/usr/bin/env python3
"""
1D time-domain finite-element model of a uniform elastic soil layer on an
elastic bedrock half-space, using a compliant (Lysmer-Kuhlemeyer) base.

Units: length m, time s, mass tonne (t), force kN, stress kPa.
  density t/m3, Vs m/s, G = rho*Vs^2 in t/(m s^2) = kPa.

Soil layer: H = 20 m, rho_s = 2.0 t/m3, Vs_s = 200 m/s, nu = 0.3 (SH wave
uses only G = rho Vs^2).  Bedrock: rho_r = 2.5 t/m3, Vs_r = 1000 m/s.
Base dashpot: c = rho_r * Vs_r * A (Lysmer-Kuhlemeyer).
Incident wave applied as effective shear force F(t) = 2 * c * v_inc(t).
"""
import json
import numpy as np
from scipy.linalg import lu_factor, lu_solve

# ----------------------------- parameters ---------------------------------
H = 20.0
rho_s = 2.0
Vs_s = 200.0
G_s = rho_s * Vs_s**2          # 80,000 kPa
rho_r = 2.5
Vs_r = 1000.0
Z_r = rho_r * Vs_r             # 2500 t/(m2 s)
A = 1.0                        # unit area (m2)
c_base = Z_r * A               # kN/(m/s)


def assemble(n_elem):
    """Linear 1D elements, consistent mass matrix."""
    n_nodes = n_elem + 1
    h = H / n_elem
    M = np.zeros((n_nodes, n_nodes))
    K = np.zeros((n_nodes, n_nodes))
    Me = rho_s * A * h / 6.0 * np.array([[2.0, 1.0], [1.0, 2.0]])
    Ke = G_s * A / h * np.array([[1.0, -1.0], [-1.0, 1.0]])
    for e in range(n_elem):
        i, j = e, e + 1
        M[i:i+2, i:i+2] += Me
        K[i:i+2, i:i+2] += Ke
    C = np.zeros((n_nodes, n_nodes))
    C[-1, -1] = c_base
    return M, K, C, h


def run_frequency(freq, n_elem=40, steps_per_period=200, n_cycles=40,
                  ramp_cycles=5.0, return_history=False):
    """Time-domain Newmark (average acceleration) analysis."""
    omega = 2.0 * np.pi * freq
    T = 1.0 / freq
    dt = T / steps_per_period
    n_steps = int(round(n_cycles * steps_per_period))
    M, K, C, h = assemble(n_elem)
    n_nodes = n_elem + 1

    # Newmark average acceleration (gamma=1/2, beta=1/4)
    gamma, beta = 0.5, 0.25
    a0 = 1.0 / (beta * dt**2)
    a1 = gamma / (beta * dt)
    Keff = K + a1 * C + a0 * M
    lu = lu_factor(Keff)

    # incident displacement amplitude U_inc, velocity v_inc = U_inc*omega*cos
    # choose U_inc = 1.0e-3 m (linear elastic, amplitude cancels in ratio)
    U_inc = 1.0e-3
    v_amp = U_inc * omega
    outcrop_acc_amp = 2.0 * omega**2 * U_inc

    u = np.zeros(n_nodes)
    v = np.zeros(n_nodes)
    acc = np.zeros(n_nodes)

    f_base = 2.0 * c_base * v_amp  # force amplitude at base node

    times = np.arange(n_steps + 1) * dt
    hist_a_surf = np.zeros(n_steps + 1)
    hist_a_base = np.zeros(n_steps + 1)
    hist_f = np.zeros(n_steps + 1)

    def force(t):
        # smooth cosine ramp over ramp_cycles periods, then constant
        tr = ramp_cycles * T
        if t < tr:
            w = 0.5 * (1.0 - np.cos(np.pi * t / tr))
        else:
            w = 1.0
        return w * f_base * np.cos(omega * t)

    # initial acceleration from equilibrium (zero at t=0 since v=0, u=0, but F(0)=0 with ramp)
    hist_a_surf[0] = 0.0
    hist_a_base[0] = 0.0
    hist_f[0] = force(0.0)

    for n in range(n_steps):
        t_n = n * dt
        t_np1 = (n + 1) * dt
        # Newmark effective load with displacement form:
        # (a0 M + a1 C + K) u_{n+1} =
        #   f_{n+1} + M (a0 u_n + (1/(beta dt)) v_n + (1/(2 beta)-1) a_n)
        #            + C (a1 u_n + (gamma/beta - 1) v_n + dt (gamma/(2 beta)-1) a_n)
        rhs = np.zeros(n_nodes)
        rhs[-1] = force(t_np1)
        rhs += M @ (a0 * u + (1.0 / (beta * dt)) * v + (1.0 / (2.0 * beta) - 1.0) * acc)
        rhs += C @ (a1 * u + (gamma / beta - 1.0) * v + dt * (gamma / (2.0 * beta) - 1.0) * acc)
        u_new = lu_solve(lu, rhs)
        acc_new = a0 * (u_new - u) - (1.0 / (beta * dt)) * v - (1.0 / (2.0 * beta) - 1.0) * acc
        v_new = v + dt * ((1.0 - gamma) * acc + gamma * acc_new)
        u, v, acc = u_new, v_new, acc_new
        hist_a_surf[n + 1] = acc[0]
        hist_a_base[n + 1] = acc[-1]
        hist_f[n + 1] = force(t_np1)

    # harmonic analysis over the last 'fit_cycles' full cycles
    fit_cycles = 10
    n_fit = int(round(fit_cycles * steps_per_period))
    idx = slice(n_steps - n_fit + 1, n_steps + 1)
    t_fit = times[idx]
    a_fit = hist_a_surf[idx]
    # least squares fit of a*cos + b*sin to avoid phase/end-point issues
    w = omega
    X = np.column_stack([np.cos(w * t_fit), np.sin(w * t_fit), np.ones_like(t_fit)])
    coef, *_ = np.linalg.lstsq(X, a_fit, rcond=None)
    a_surf_amp = np.hypot(coef[0], coef[1])
    # base motion fit
    a_base_fit = hist_a_base[idx]
    coefb, *_ = np.linalg.lstsq(X, a_base_fit, rcond=None)
    a_base_amp = np.hypot(coefb[0], coefb[1])

    amp = a_surf_amp / outcrop_acc_amp
    if return_history:
        return amp, times, hist_a_surf, hist_a_base, outcrop_acc_amp
    return amp


def analytic(freq):
    omega = 2.0 * np.pi * freq
    ks = omega / Vs_s
    a = ks * H
    zratio = (rho_s * Vs_s) / (rho_r * Vs_r)
    denom = np.cos(a) - 1j * zratio * np.sin(a)
    return abs(1.0 / denom)


if __name__ == "__main__":
    print("Analytic (elastic layer on half-space):")
    for f in (1.25, 2.5):
        print(f"  f={f} Hz: {analytic(f):.6f}")

    print("\nTime-domain FE convergence:")
    for f in (1.25, 2.5):
        print(f" -- f={f} Hz --")
        for ne, spp in [(20, 100), (40, 200), (80, 400), (40, 400), (80, 800)]:
            amp = run_frequency(f, n_elem=ne, steps_per_period=spp,
                                n_cycles=40, ramp_cycles=5.0)
            print(f"  ne={ne:3d}, steps/period={spp:3d}: amp={amp:.6f}")
