import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
EI,k,P=5e4,1e4,500; lam=(k/(4*EI))**0.25
x=np.linspace(0,15,300); w=P*lam/(2*k)*np.exp(-lam*x)*(np.cos(lam*x)+np.sin(lam*x))*1e3
# Tellus3D nodal settlements, Load phase, h=0.125 m, strip 0.04 m
xf=[0,.519,1.019,2.017,3.016,4.015,5.013,6.636,8.009,10.007,14.001]
wf=[11.819,11.212,9.847,6.344,3.219,1.110,-0.018,-0.507,-0.374,-0.103,0.027]
plt.plot(x,w,label="Hetenyi closed form",color="#4269d0")
plt.plot(xf,wf,"o",label="Tellus3D (FE)",color="#ef8a3a")
plt.gca().invert_yaxis(); plt.xlabel("distance from load x [m]"); plt.ylabel("settlement [mm]")
plt.legend(); plt.grid(alpha=.3); plt.title("Beam on Winkler foundation, P = 500 kN")
plt.savefig("deflection_profile.png",dpi=120,bbox_inches="tight")
print(lam, P*lam/(2*k)*1e3, P/(4*lam))
