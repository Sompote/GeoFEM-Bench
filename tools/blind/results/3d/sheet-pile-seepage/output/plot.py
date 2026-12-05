import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
x=[-50,-30,-20,-10,-5,-2,0,2,5,10,20,30,50]
h=[4,3.98222,3.91440,3.58680,3.08178,2.51403,2.0,1.48596,0.91822,0.41320,0.08560,0.01778,0]
hs=[0.5,0.25,0.125]; r=[0.4406,0.4336,0.4312]
fig,ax=plt.subplots(1,2,figsize=(10,3.8))
ax[0].plot(x,h,"o-",color="#2a6fb0"); ax[0].set_xlabel("x [m] (wall at x = 0)"); ax[0].set_ylabel("head h [m]")
ax[0].set_title("Head along the impermeable base (z = -10 m)"); ax[0].grid(alpha=.3)
ax[1].plot(hs,np.array(r)*4e-5*1e5,"o-",color="#2a6fb0",label="Tellus3D (wall t = 0.05 m)")
ax[1].set_xscale("log"); ax[1].invert_xaxis(); ax[1].set_xlabel("element size [m]"); ax[1].set_ylabel("q [1e-5 m3/s/m]")
ax[1].set_title("Mesh convergence of flow rate"); ax[1].grid(alpha=.3); ax[1].legend()
plt.tight_layout(); plt.savefig("results.png",dpi=130)
