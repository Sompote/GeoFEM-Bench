import json, math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d=json.load(open("analysis.json")); rows=d["rows"]; aeq=0.0508882; cu=50; G=5000; p0=200
P=np.array([r[0] for r in rows]); C=np.array([r[1] for r in rows])/aeq
x=np.linspace(1,8,100)
fig,ax=plt.subplots(1,2,figsize=(10,4))
ax[0].plot(C,P,"o",color="#1f5fa8",label="Tellus3D (fine mesh)")
ax[0].plot(x,p0+4/3*cu+4*cu*np.log(x),"-",color="#888",label="Hill: p0+4cu/3+4cu ln(c/a)")
k=(G/cu)**(1/3); A,B=d["fit"]
ax[0].axvline(k,ls=":",color="k"); ax[0].axhline(A+B*math.log(k),ls="--",color="#c0392b",label=f"p_lim (FE) = {A+B*math.log(k):.0f} kPa")
ax[0].set_xlabel("plastic radius / cavity radius c/a"); ax[0].set_ylabel("cavity pressure p [kPa]"); ax[0].legend(fontsize=8); ax[0].grid(alpha=.3)
U=np.array([r[3] for r in rows if r[3] is not None]); PU=np.array([r[0] for r in rows if r[3] is not None])
ax[1].plot(U/aeq,PU,"o-",color="#1f5fa8",label="Tellus3D wall displacement")
uu=np.linspace(0.001,1.3,200); cth=(3*G*uu/cu)**(1/3)
ax[1].plot(uu,p0+4/3*cu+4*cu*np.log(cth),"-",color="#888",label="small-strain theory")
ax[1].axvline(1/3,ls=":",color="k"); ax[1].set_xlabel("u_a / a0 (small strain)"); ax[1].set_ylabel("p [kPa]"); ax[1].set_xlim(0,1.3); ax[1].set_ylim(300,700); ax[1].legend(fontsize=8); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig("pressure_curves.png",dpi=120)
