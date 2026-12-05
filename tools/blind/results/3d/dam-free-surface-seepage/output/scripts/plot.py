import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=json.load(open('../results.json'))
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
for es,c in zip(['1.0','0.5','0.25'],['#9ab','#58a','#124']):
    r=R[es]; x=np.array(r['x'])
    ax[0].plot(x,np.array(r['q_sat'])*1e6,color=c,label=f'h = {es} m')
    ax[1].plot(x,r['phreatic'],color=c,label=f'FE phreatic, h = {es} m')
xx=np.linspace(0,10,101); ax[1].plot(xx,np.sqrt(64-6*xx),'k--',label='Dupuit parabola (reference)')
ax[0].set_xlabel('x [m]'); ax[0].set_ylabel('q through vertical section [1e-6 m³/s/m]'); ax[0].set_ylim(2.5,3.5); ax[0].legend(); ax[0].grid(alpha=.3)
ax[1].set_xlabel('x [m]'); ax[1].set_ylabel('z [m]'); ax[1].set_ylim(0,10); ax[1].legend(); ax[1].grid(alpha=.3)
ax[0].set_title('Discharge per section (saturated zone)'); ax[1].set_title('Phreatic surface')
plt.tight_layout(); plt.savefig('../discharge_phreatic.png',dpi=130)
for es in ['1.0','0.5','0.25']:
    r=R[es]; x=np.array(r['x']); q=np.array(r['q_sat']); m=(x>=1.5)&(x<=8.5)
    print(es,r['mesh'],'%.4e %.4e %.4e'%(q[m].mean(),q[m].min(),q[m].max()), 'exit', r['phreatic'][-1])
