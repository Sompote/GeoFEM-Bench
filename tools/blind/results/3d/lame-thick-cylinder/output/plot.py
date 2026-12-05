import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import post
d=post.d; r=d[:,0]
E,nu=20000.,0.3
fig,ax=plt.subplots(1,2,figsize=(10,4))
rr=np.linspace(1,2.05,100)
A,B=np.linalg.lstsq(np.vstack([r[(r>1.1)&(r<1.75)],1/r[(r>1.1)&(r<1.75)]]).T,d[(r>1.1)&(r<1.75),1]*1000,rcond=None)[0]
ax[0].plot(r,d[:,1]*1000,'o',ms=4,label='Tellus3D nodes (z=0 plane)'); ax[0].plot(rr,A*rr+B/rr,'-',label='fit u=Ar+B/r (1.1<r<1.75)')
ax[0].set_xlabel('r [m]'); ax[0].set_ylabel('radial displacement u_r [mm]'); ax[0].legend(); ax[0].grid(alpha=.3)
C=E/((1+nu)*(1-2*nu)); st=C*((1-nu)*(A+B/rr**2)+nu*(A-B/rr**2))/1000
ax[1].plot(r,d[:,2],'o',ms=4,label='Tellus3D nodal hoop stress'); ax[1].plot(rr,st,'-',label='from displacement fit')
ax[1].set_xlabel('r [m]'); ax[1].set_ylabel('hoop stress [kPa]'); ax[1].legend(); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig('../output/profiles.png',dpi=120)
