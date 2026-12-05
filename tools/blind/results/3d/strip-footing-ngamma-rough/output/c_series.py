import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
# Tellus3D collapse pressures, 0.25 m mesh, rigid rough block, single load stage
c = np.array([2, 3, 3, 4, 5, 6, 8, 8.0])
q = np.array([326.4, 343.2, 337.6, 391.8, 399.6, 430.6, 517.6, 474.4])
sel = c >= 2
p = np.polyfit(c[sel], q[sel], 1)
sel2 = (c >= 3) & (c <= 6); p2 = np.polyfit(c[sel2], q[sel2], 1)
sel3 = c >= 3; p3 = np.polyfit(c[sel3], q[sel3], 1)
print("fits slope,intercept:", p, p2, p3)
qult = float(np.mean([p[1], p2[1], p3[1]]))
print("q_ult(c->0) =", qult, " N_gamma =", qult / (0.5 * 18 * 2))
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(c, q, "o", label="Tellus3D collapse load (0.25 m mesh)")
ax.plot([0.5, 0.5], [229, 237.5], "s", color="grey", label="c' = 0.5 kPa direct (premature, see text)")
cc = np.linspace(0, 8.5, 50); ax.plot(cc, np.polyval(p, cc), "-", label=f"fit: q = {p[1]:.0f} + {p[0]:.1f} c'")
ax.set_xlabel("cohesion c' [kPa]"); ax.set_ylabel("ultimate pressure q_ult [kPa]")
ax.grid(alpha=.3); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig("c_series.png", dpi=150)
