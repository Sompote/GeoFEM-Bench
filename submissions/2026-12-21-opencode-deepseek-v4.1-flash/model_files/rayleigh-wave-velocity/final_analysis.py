#!/usr/bin/env python3
"""Post-process FEM seismograms, check convergence, and create plots."""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

OUT = "output"


def peak_time(t, s):
    i = np.argmax(np.abs(s))
    dt = t[1] - t[0]
    if 0 < i < len(s) - 1:
        y0, y1, y2 = s[i - 1], s[i], s[i + 1]
        den = y0 - 2.0 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den != 0 else 0.0
    else:
        off = 0.0
    return t[i] + off * dt, s[i]


def exact_rayleigh(nu, vs):
    # Rayleigh secular equation: (2 - k^2)^2 = 4 sqrt(1-k^2) sqrt(1 - k^2 (vs/vp)^2)
    ratio = (1.0 - 2.0 * nu) / (2.0 * (1.0 - nu))  # (vs/vp)^2

    def f(k):
        return (2.0 - k * k) ** 2 - 4.0 * np.sqrt(1.0 - k * k) * np.sqrt(1.0 - ratio * k * k)

    k = brentq(f, 0.5, 0.999)
    return k, k * vs


def main():
    k_ray, c_ray = exact_rayleigh(0.25, 200.0)
    print(f"Exact Rayleigh: cR/Vs={k_ray:.9f}, cR={c_ray:.4f} m/s")

    print("\n10 Hz Ricker peak arrival times (vertical uy) and velocity from x=20,40:")
    f10 = [(1.0, "seismograms_f10_h1.npz"),
           (0.5, "seismograms_f10_h0.5.npz"),
           (0.25, "seismograms_f10_h0.25.npz")]
    h10, v10, t20_10, t40_10 = [], [], [], []
    for h, fn in f10:
        d = np.load(f"{OUT}/{fn}")
        t = d["t"]
        t20, a20 = peak_time(t, d["uy_20"])
        t40, a40 = peak_time(t, d["uy_40"])
        v = 20.0 / (t40 - t20)
        h10.append(h); v10.append(v); t20_10.append(t20); t40_10.append(t40)
        print(f"  h={h:5.2f} m: t20={t20:.5f} s, t40={t40:.5f} s, dt={t40-t20:.5f} s, "
              f"v={v:.2f} m/s, amps=({a20:.4e},{a40:.4e})")
    h10 = np.array(h10); v10 = np.array(v10)
    c10 = np.polyfit(h10 ** 2, v10, 1)
    print(f"  10 Hz h^2 extrapolation -> v_inf={c10[1]:.2f} m/s")

    print("\n10 Hz peak velocities over other station pairs (h=0.5):")
    d = np.load(f"{OUT}/seismograms_f10_h0.5.npz")
    t = d["t"]
    ts = {x: peak_time(t, d[f"uy_{x:g}"])[0] for x in [10., 20., 30., 40., 60., 80.]}
    for x1, x2 in [(10., 20.), (20., 30.), (30., 40.), (40., 60.), (60., 80.)]:
        print(f"  {x1:.0f}->{x2:.0f} m: v={ (x2-x1)/(ts[x2]-ts[x1]):.2f} m/s")

    print("\n20 Hz Ricker check (shorter pulse, better separation from body waves):")
    f20 = [(0.5, "seismograms_f20_h0.5.npz"), (0.25, "seismograms_f20_h0.25.npz")]
    h20, v20 = [], []
    for h, fn in f20:
        d = np.load(f"{OUT}/{fn}")
        t = d["t"]
        t20, _ = peak_time(t, d["uy_20"])
        t40, _ = peak_time(t, d["uy_40"])
        v = 20.0 / (t40 - t20)
        h20.append(h); v20.append(v)
        print(f"  h={h:5.2f} m: t20={t20:.5f} s, t40={t40:.5f} s, dt={t40-t20:.5f} s, v={v:.2f} m/s")
    h20 = np.array(h20); v20 = np.array(v20)
    c20 = np.polyfit(h20 ** 2, v20, 1)
    print(f"  20 Hz h^2 extrapolation -> v_inf={c20[1]:.2f} m/s")

    # --- waveforms plot for the finest 10 Hz run ---
    d = np.load(f"{OUT}/seismograms_f10_h0.25.npz")
    t = d["t"]
    fig, axs = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    for ax, comp, ylabel in [(axs[0], "uy", "vertical displacement $u_y$ (m)"),
                             (axs[1], "ux", "horizontal displacement $u_x$ (m)")]:
        for xs, col in [(20., "C0"), (40., "C3")]:
            s = d[f"{comp}_{xs:g}"]
            tp, amp = peak_time(t, s)
            ax.plot(t, s, color=col, label=f"x={xs:.0f} m (peak {tp:.4f} s)")
            ax.axvline(tp, color=col, ls=":", lw=1)
        ax.set_ylabel(ylabel); ax.grid(alpha=0.3); ax.legend(loc="upper right", fontsize=8)
    axs[1].set_xlabel("time (s)"); axs[1].set_xlim(0.15, 0.45)
    axs[0].set_title("FEM surface seismograms, 10 Hz Ricker, h=0.25 m")
    plt.tight_layout()
    plt.savefig(f"{OUT}/waveforms.png", dpi=150)
    plt.close(fig)

    # --- convergence plot ---
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    ax.plot(h10 ** 2, v10, "o-", label="10 Hz peak (20-40 m)")
    ax.plot(h20 ** 2, v20, "s--", label="20 Hz peak (20-40 m)")
    ax.axhline(c_ray, color="k", ls=":", label=f"Rayleigh equation {c_ray:.2f} m/s")
    hh = np.linspace(0, max(h10 ** 2) * 1.05, 50)
    ax.plot(hh, np.polyval(c10, hh), "C0:", alpha=0.6)
    ax.plot(hh, np.polyval(c20, hh), "C1:", alpha=0.6)
    ax.set_xlabel("$h^2$ (m$^2$)")
    ax.set_ylabel("velocity from peak delay (m/s)")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)
    ax.set_title("Mesh convergence of peak-delay velocity")
    plt.tight_layout()
    plt.savefig(f"{OUT}/convergence.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
