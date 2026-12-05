import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
r={}
for h in ['05','10']:
    d=json.load(open(f'output/tellus_dyn_h{h}.json')); m=d['monitors'][0]; b=d['monitors'][1]
    r[h]=(np.array(d['t']),np.array(m['a_x'])/9.81,np.array(m['a_y'])/9.81,np.array(b['a_x'])/9.81,np.array(b['a_y'])/9.81)
    print(h,'pgaE %.4f pgaN %.4f'%(abs(r[h][1]).max(),abs(r[h][2]).max()), 'tE',r[h][0][abs(r[h][1]).argmax()],'tN',r[h][0][abs(r[h][2]).argmax()])
t,aE,aN,bE,bN=r['05']
fig,ax=plt.subplots(2,1,figsize=(9,6),sharex=True)
for a,s,bb,c in [(ax[0],aE,bE,'E'),(ax[1],aN,bN,'N')]:
    a.plot(t,bb,color='0.6',lw=0.7,label='input, 50 m (recorded)')
    a.plot(t,s,color='C0',lw=0.8,label='surface, Tellus3D h=0.5 m')
    a.set_ylabel(f'a_{c} [g]');a.legend(loc='upper right');a.grid(alpha=.3)
ax[1].set_xlabel('t [s] (from 22 s of record)')
plt.tight_layout();plt.savefig('output/surface_acc.png',dpi=120)
