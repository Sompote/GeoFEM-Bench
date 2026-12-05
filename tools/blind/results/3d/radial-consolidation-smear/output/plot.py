import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, radial1d as R, math, json
t=[0,0.05,0.1,0.25,0.5]+[0.5*i for i in range(2,41)]+[25,30,40,60,100,200]
# fine-mesh Tellus3D max plate settlement per phase [mm] (from calculate output)
s=[0.04977,0.06018,0.06579,0.08022,0.10304,0.14755,0.19119,0.23402,0.27606,0.31732,0.35781,0.39755,0.43655,0.47484,
0.51241,0.54929,0.58548,0.62101,0.65587,0.69009,0.72368,0.75665,0.78900,0.82076,0.85193,0.88252,0.91254,0.94201,0.97094,
0.99933,1.02719,1.05454,1.08138,1.10773,1.13358,1.15896,1.18387,1.20832,1.23232,1.25587,1.27899,1.30168,1.32395,1.34581,
1.54227,1.70551,1.95237,2.23861,2.44160,2.50434]
sinf=2.50664
U=np.array(s)/sinf
T=[x for x in t if x>0]
oS,_=R.run(S=1/99000.,times=T); o0,_=R.run(S=0.,times=T)
tt=np.linspace(0,200,400)
plt.figure(figsize=(7,4.5))
plt.plot(tt,[R.hansbo(x) for x in tt],'k-',lw=1.2,label="Hansbo (1981) closed form, circular cell")
plt.plot(T,[o0[x] for x in T],'--',color='tab:blue',label="1D radial Biot check, incompressible")
plt.plot(T,[oS[x] for x in T],':',color='tab:orange',label="1D radial Biot check, Kw/n as Tellus3D")
plt.plot(t,U,'o',ms=3.5,color='tab:red',label="Tellus3D 3D unit cell (raw)")
for d in (5,20): plt.axvline(d,color='grey',lw=0.6)
plt.xscale('symlog',linthresh=1); plt.xlim(0,200); plt.ylim(0,1)
plt.xlabel("time [days]"); plt.ylabel("average degree of consolidation U [-]"); plt.legend(fontsize=8); plt.grid(alpha=0.3)
plt.tight_layout(); plt.savefig("U_vs_time.png",dpi=130)
json.dump({"t":t,"U_tellus_raw":list(U)},open("U_vs_time_tellus.json","w"))
