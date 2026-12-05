import numpy as np, json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
E=2000;k=1e-9;gw=9.81;H=10;q=100;yr=365.25*86400
m=(2*np.arange(4000)+1)*np.pi/2
U=lambda Tv:1-np.sum(2/m**2*np.exp(-m**2*Tv))
ub=lambda Tv:np.sum(2/m*np.sin(m)*np.exp(-m**2*Tv))
# Terzaghi (incompressible water)
cv=k*E/gw
# 1D with Tellus3D water stiffness Kw/n = 99000 kPa (nu_u=0.495)
Kn=99000.; u0=q*Kn/(Kn+E); cvc=k/(gw*(1/E+1/Kn))
fe_t=[0,1/365.25,5/365.25,20/365.25,60/365.25,0.5,1,2,5,10]
fe_s=[0.009901,0.017709,0.026138,0.041981,0.065400,0.106683,0.146938,0.203740,0.312915,0.410795]
rows=[]
for t,s in zip(fe_t,fe_s):
    Tv=cv*t*yr/H**2; Tc=cvc*t*yr/H**2
    st=q*H/E*U(Tv) if t>0 else 0; sc=q*H/E-(q*H/E-u0*H/E*0+0)*0  # placeholder
    sc=q*H/E-u0*H/E*(1-U(Tc)) if t>0 else (q-u0)*H/E
    rows.append((t,s,st,sc))
    print(f"{t:8.4f} FE={s:.4f} Terzaghi={st:.4f} 1D-compressible={sc:.4f}")
print("u_base 2yr Terzaghi",q*ub(cv*2*yr/H**2)," compressible",u0*ub(cvc*2*yr/H**2))
tt=np.logspace(-3,1.2,200)
plt.figure(figsize=(6,4))
plt.semilogx(tt,[q*H/E*U(cv*t*yr/H**2) for t in tt],'k-',label='Terzaghi exact')
plt.semilogx(fe_t[1:],fe_s[1:],'o',color='C0',label='Tellus3D (0.25 m mesh)')
plt.gca().invert_yaxis(); plt.xlabel('time [years]'); plt.ylabel('surface settlement [m]')
plt.grid(True,which='both',alpha=.3); plt.legend(); plt.tight_layout(); plt.savefig('settlement_time.png',dpi=120)
