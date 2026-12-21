#!/usr/bin/env python3
"""Generate time histories, frequency sweep and report figures."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fem_1d import run_frequency, analytic

# 1. Long-duration / ramp / convergence checks
print("Steady-state duration checks (ne=80, dt=T/400):")
for f in (1.25, 2.5):
    for cyc in (20, 40, 80):
        a = run_frequency(f, n_elem=80, steps_per_period=400,
                          n_cycles=cyc, ramp_cycles=5.0)
        print(f"  f={f:4.2f} Hz, cycles={cyc:3d}: {a:.6f}")

# 2. Time histories for plotting (last 10 cycles of steady state)
fig, axes = plt.subplots(2, 1, figsize=(7.5, 7.0), sharex=False)
for ax, f in zip(axes, (1.25, 2.5)):
    amp, t, a_s, a_b, out_amp = run_frequency(
        f, n_elem=80, steps_per_period=400, n_cycles=50,
        ramp_cycles=5.0, return_history=True)
    # show last 6 cycles
    T = 1.0 / f
    mask = t >= t[-1] - 6.0 * T
    ax.plot(t[mask], a_s[mask] / out_amp, label="Surface (FE)")
    # outcrop reference: 2*omega^2*U*cos(omega t)
    U = 1.0e-3
    omega = 2 * np.pi * f
    ax.plot(t[mask], np.cos(omega * t[mask]), "--", lw=1.0,
            label="Rock outcrop (input)")
    ax.set_ylabel("Acceleration / outcrop amp.")
    ax.set_xlabel("Time (s)")
    ax.set_title(f"f = {f} Hz: steady-state surface vs outcrop motion (ratio = {amp:.3f})")
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right", fontsize=8)

plt.tight_layout()
plt.savefig("time_histories.png", dpi=150)
plt.close()

# 3. Frequency sweep FE vs analytic
freqs = np.linspace(0.25, 4.0, 31)
amp_fe = []
for f in freqs:
    amp_fe.append(run_frequency(f, n_elem=40, steps_per_period=150,
                                n_cycles=30, ramp_cycles=4.0))
f_dense = np.linspace(0.05, 4.0, 500)
amp_an = [analytic(f) for f in f_dense]

fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.plot(f_dense, amp_an, "-", label="Analytic elastic layer on half-space")
ax.plot(freqs, amp_fe, "o", ms=4, label="Time-domain FE (compliant base)")
for f in (1.25, 2.5):
    a = analytic(f)
    ax.annotate(f"f={f} Hz\nA={a:.3f}", xy=(f, a),
                xytext=(f + 0.15, a + 0.4), fontsize=8,
                arrowprops=dict(arrowstyle="->", lw=0.8))
ax.set_xlabel("Frequency (Hz)")
ax.set_ylabel("Surface / rock outcrop acceleration")
ax.set_title("Acceleration transfer function")
ax.grid(alpha=0.3)
ax.legend(fontsize=8)
plt.tight_layout()
plt.savefig("transfer_function.png", dpi=150)
plt.close()

print("Figures written.")
