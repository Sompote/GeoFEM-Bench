"""Post-processing of the Tellus3D undrained triaxial test (Soft Soil = MCC cap, M = 1).

FE data: stresses at the sample centre (0.25, 0.25, -2) (uniform zone) at the end of each
load-controlled undrained shear phase, fine mesh (1920 tetrahedra), Tellus3D 0.1.0.
"""
import json, math
import numpy as np
from scipy.optimize import least_squares, brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p0, s3 = 200.0, 200.0
lam, kap, M_in = 0.1, 0.02, 1.0
# (q applied, p' from FE)
fe = np.array([
    [0.0, 200.000], [20.0, 198.394], [40.0, 193.415], [60.0, 184.561], [80.0, 170.588],
    [100.0, 148.043], [110.0, 129.497], [111.0, 127.019], [112.0, 124.336],
    [112.5, 122.902], [113.0, 121.394], [113.5, 119.803]])
q, p = fe[:, 0], fe[:, 1]
u = s3 + q / 3.0 - p        # excess pore pressure (checked against FE output: 118.02 at q=113.5)

# fit undrained MCC path ln p' = ln p0 - Lambda ln(1 + eta^2/M^2) to FE points (Lambda, M free)
def res(x):
    L, M = x
    return np.log(p) - (math.log(p0) - L * np.log(1 + (q / p / M) ** 2))
sol = least_squares(res, [0.7, 1.1])
L_fit, M_fit = sol.x
p_cs = p0 * 2.0 ** (-L_fit)
q_cs = M_fit * p_cs
u_cs = s3 + q_cs / 3 - p_cs

# closed-form MCC for comparison
Lam = (lam - kap) / lam
p_an = p0 * 2 ** (-Lam); q_an = M_in * p_an; u_an = s3 + q_an / 3 - p_an
def p_mcc(qq):
    if qq == 0: return p0
    return brentq(lambda pp: lam*math.log(pp) + (lam-kap)*math.log(1+(qq/pp/M_in)**2) - lam*math.log(p0), qq/M_in*1.0000001, p0)
dev = [p[i] - p_mcc(q[i]) for i in range(len(q))]

out = dict(Lambda_fit=L_fit, M_fit=M_fit, p_cs=p_cs, q_cs=q_cs, u_cs=u_cs,
           closed_form=dict(p=p_an, q=q_an, u=u_an), max_dev_p_vs_closed_form=max(map(abs, dev)),
           last_converged=dict(q=113.5, p=119.803, u=float(u[-1])), collapse_q=113.5 + 0.969 * 0.5)
print(json.dumps(out, indent=2))
with open("/home/agent3d/runs/triaxial-mcc-undrained/app/output/postprocess_results.json", "w") as f:
    json.dump(out, f, indent=2)

# plot
qq = np.linspace(0, q_an * 0.99999, 200)
pp = [p_mcc(x) for x in qq]
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
ax[0].plot(pp, qq, "-", color="#4a6fa5", label="MCC closed form (M=1)")
ax[0].plot(p, q, "o", color="#c8553d", ms=5, label="Tellus3D FE")
ax[0].plot([0, 220], [0, 220], "--", color="grey", lw=0.8, label="CSL q = p'")
ax[0].plot(p_cs, q_cs, "*", color="k", ms=10, label="critical state (FE fit)")
ax[0].set_xlim(0, 220); ax[0].set_ylim(0, 140)
ax[0].set_xlabel("p' [kPa]"); ax[0].set_ylabel("q [kPa]"); ax[0].legend(fontsize=8); ax[0].set_title("Effective stress path")
ax[1].plot(q, u, "o-", color="#c8553d", ms=5, label="Tellus3D FE")
ax[1].plot(qq, [200 + a/3 - b for a, b in zip(qq, pp)], "-", color="#4a6fa5", lw=1, label="MCC closed form")
ax[1].set_xlabel("q [kPa]"); ax[1].set_ylabel("excess pore pressure [kPa]"); ax[1].legend(fontsize=8); ax[1].set_title("Excess pore pressure")
fig.tight_layout(); fig.savefig("/home/agent3d/runs/triaxial-mcc-undrained/app/output/stress_path.png", dpi=130)
