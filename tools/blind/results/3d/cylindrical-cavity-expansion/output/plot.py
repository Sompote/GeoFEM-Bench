import json, numpy as np, math, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
d=json.load(open('fit.json')); cu,G,s0=50,5000,200
r=np.array(d['rows']); p=r[:,0]; e=r[:,4]
fig,ax=plt.subplots(figsize=(7,4.5))
ee=np.logspace(-2.5,0.6,100)
ax.plot(ee,s0+cu*(1+np.log(G/cu))+cu*np.log(ee),color='#888888',lw=1.5,label='Closed form, incompressible: Δp = cu[1+ln(G/cu)+ln(ΔV/V)]')
ax.plot(e,p,'o',color='#1f5fa8',ms=7,label='Tellus3D FE (ν = 0.49), ΔV/V = 2u/a₀')
ax.axvline(1,color='#c0392b',ls='--',lw=1); ax.axhline(479.6,color='#c0392b',ls=':',lw=1)
ax.annotate('p_limit ≈ 479.6 kPa\n(ΔV/V → 1)',xy=(1,479.6),xytext=(0.06,500),arrowprops=dict(arrowstyle='->',color='#c0392b'),color='#c0392b')
ax.set_xscale('log'); ax.set_xlabel('Cavity volumetric strain ΔV/V (–)'); ax.set_ylabel('Cavity pressure p (kPa, total)')
ax.set_title('Undrained cylindrical cavity expansion: pressure vs. volumetric strain'); ax.grid(alpha=.3,which='both')
ax.legend(loc='upper left',fontsize=8,frameon=False); fig.tight_layout(); fig.savefig('pressure_expansion.png',dpi=150)
