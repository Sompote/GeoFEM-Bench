import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
EA,k,Kb,L,P=1.5e7,3e4,2e5,20.0,1000.0
mu=np.sqrt(k/EA); Om=Kb/(EA*mu)
Pb=P*Om/(np.sinh(mu*L)+Om*np.cosh(mu*L)); wb=Pb/Kb
x=np.linspace(0,L,201)  # height above base
w=wb*(np.cosh(mu*x)+Om*np.sinh(mu*x)); N=EA*mu*wb*(np.sinh(mu*x)+Om*np.cosh(mu*x))
print("exact head settlement mm",w[-1]*1e3,"base load kN",Pb)
# Tellus3D, h=0.5 m mesh, pile column nodes (x=0,y=0) and sigma_zz at centre line (A=1 m2)
zf=np.array([0,-2,-4,-6,-8,-10,-12,-14,-16,-18,-20])
wf=np.array([1.79189,1.66412,1.55089,1.45010,1.36089,1.28257,1.21450,1.15614,1.10702,1.06677,1.03572])
zN=np.array([-0.125,-2,-4,-6,-8,-10,-12,-14,-16,-18,-19.875])
Nf=np.array([999.9,897.3,801.0,711.2,627.1,548.0,473.3,402.3,334.6,269.6,207.7])
fig,ax=plt.subplots(1,2,figsize=(8,5),sharey=True)
ax[0].plot(w*1e3,x-L,"k-",label="closed form"); ax[0].plot(wf,zf,"o",color="tab:blue",label="Tellus3D")
ax[0].set_xlabel("settlement w [mm]"); ax[0].set_ylabel("z [m]"); ax[0].legend(); ax[0].grid(alpha=.3)
ax[1].plot(N,x-L,"k-",label="closed form"); ax[1].plot(Nf,zN,"o",color="tab:blue",label="Tellus3D")
ax[1].set_xlabel("axial force N [kN]"); ax[1].legend(); ax[1].grid(alpha=.3)
fig.tight_layout(); fig.savefig("profiles.png",dpi=130)
