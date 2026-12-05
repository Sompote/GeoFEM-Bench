import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, json
L=[10,20,40]; uc=[8.449,8.773,8.936]
uinf=2*uc[2]-uc[1]
fig,ax=plt.subplots(1,2,figsize=(10,4))
ax[0].plot([1/l for l in L],uc,'o-',label='FE centre settlement')
ax[0].plot([0,1/20],[uinf,uc[1]],'--',color='grey',label='1/L extrapolation')
ax[0].plot([0],[uinf],'s',color='k'); ax[0].set_xlabel('1/L  (L = lateral extent = depth, m)')
ax[0].set_ylabel('settlement at centre (mm)'); ax[0].legend(); ax[0].grid(alpha=.3)
ax[0].set_title('Domain-size study (graded mesh)')
r=[0,0.1792,0.3529,0.5159,0.6633,0.7904,0.8936,0.9316,0.9696,1.0,1.0162,1.0968,1.2581,1.5,2,3,4,5]
u=[8.936,8.862,8.646,8.301,7.846,7.307,6.712,6.428,6.100,5.766,5.547,4.792,3.871,3.081,2.190,1.376,0.984,0.753]
ax[1].plot(r,u,'o-',ms=3,label='FE, L = 40 m (x-axis)')
ax[1].plot(r,[v+uinf-uc[2] for v in u],'-',color='grey',label='FE + truncation shift')
ax[1].axvline(1,ls=':',color='k'); ax[1].invert_yaxis()
ax[1].set_xlabel('r (m)'); ax[1].set_ylabel('surface settlement (mm)'); ax[1].legend(); ax[1].grid(alpha=.3)
ax[1].set_title('Surface settlement profile')
plt.tight_layout(); plt.savefig('settlement_plots.png',dpi=130)
