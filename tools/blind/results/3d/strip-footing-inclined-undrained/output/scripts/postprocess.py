"""Convert Tellus3D strength-reduction factors into (V,H) failure points and interpolate V_ult at H/(B cu)=0.5."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
cu, B = 50.0, 2.0
runs = [  # (mesh, nu, Vq kPa, Hq kPa, Msf) -- from Tellus3D calculate output
 ("coarse 0.15 m", 0.30, 150, 0.0, 1.7758), ("coarse 0.15 m", 0.30, 150, 15.0, 1.5879), ("coarse 0.15 m", 0.30, 150, 17.5, 1.5629),
 ("coarse 0.15 m", 0.49, 150, 0.0, 1.9269),
 ("fine 0.10 m", 0.30, 150, 0.0, 1.7625), ("fine 0.10 m", 0.30, 150, 15.0, 1.5508), ("fine 0.10 m", 0.30, 150, 16.5, 1.5534),
 ("fine 0.10 m", 0.30, 150, 18.0, 1.4844), ("fine 0.10 m", 0.49, 150, 16.5, 1.5531)]
green = lambda h: 1 + np.pi/2 + np.arccos(h) + np.sqrt(1 - h**2)
rows = []
for m, nu, V, H, F in runs:
    v, h = F*V/cu, F*H/cu
    rows.append(dict(mesh=m, nu=nu, Vq=V, Hq=H, Msf=F, v=v, h=h, V_kNm=v*B*cu, H_kNm=h*B*cu))
fine = [r for r in rows if r["mesh"].startswith("fine") and r["Hq"] > 0]
h = np.array([r["h"] for r in fine]); v = np.array([r["v"] for r in fine])
p = np.polyfit(h, v, 1); v05 = np.polyval(p, 0.5)
res = dict(points=rows, fit=list(p), v_at_h05=v05, V_ult=v05*B*cu, green_h05=green(0.5))
json.dump(res, open("results.json", "w"), indent=1)
for r in rows: print(r)
print("v(0.5)=%.3f V_ult=%.1f kN/m  (Green %.3f -> %.1f)" % (v05, v05*B*cu, green(0.5), green(0.5)*B*cu))
hh = np.linspace(0, 1, 200)
plt.figure(figsize=(6, 4.2))
plt.plot(hh, green(hh), color="0.4", lw=1.5, label="Green (1954) closed form, for comparison")
for m, mk, c in [("coarse", "s", "#d08c2f"), ("fine", "o", "#2f6fb0")]:
    sel = [r for r in rows if r["mesh"].startswith(m)]
    plt.scatter([r["h"] for r in sel], [r["v"] for r in sel], marker=mk, color=c, label=f"Tellus3D SRM, {m} mesh", zorder=3)
plt.scatter([0.5], [v05], marker="*", s=160, color="#b02f2f", label=f"interpolated V_ult = {v05*B*cu:.0f} kN/m", zorder=4)
plt.xlabel("H / (B cu)"); plt.ylabel("V / (B cu)"); plt.xlim(0, 1.05); plt.ylim(0, 5.6); plt.grid(alpha=.3); plt.legend(fontsize=8, loc="lower left")
plt.tight_layout(); plt.savefig("VH_failure_envelope.png", dpi=150)
