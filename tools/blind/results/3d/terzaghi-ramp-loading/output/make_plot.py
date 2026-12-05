import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cv=1e-9*2000/9.81*365.25*86400; H=10; m=(2*np.arange(3000)+1)*np.pi/2
Ur=lambda T: T-2*np.sum((1-np.exp(-m**2*T))/m**4) if T>0 else 0.0
def s(t):
    Tc=cv/H**2; T=cv*t/H**2
    return 0.5/Tc*(Ur(T)-(Ur(T-Tc) if t>1 else 0))
r=json.load(open('res_final_20_h05.json'))
t=[0]+[float(k.split('_')[1]) for k in r]; sf=[0]+[-v['uz']['values'][0]['value'] for v in r.values()]
tt=np.linspace(0,3,301)
fig,ax=plt.subplots(figsize=(7,4.2))
ax.plot(tt,[s(x) for x in tt],color='#333333',lw=1.5,label='Olson (1977) analytical')
ax.plot(t,sf,'o',color='#2a6fdb',ms=5,label='Tellus3D FE (final model)')
ax.axvline(1,color='#999999',ls=':',lw=1); ax.text(1.03,0.02,'end of ramp',color='#666666')
ax.invert_yaxis(); ax.set_xlabel('time [years]'); ax.set_ylabel('surface settlement [m]')
ax.set_xlim(0,3); ax.grid(alpha=.3); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig('settlement_time.png',dpi=150)
for k in ['ramp_0.50','ramp_1.00','hold_3.00']: print(k, -r[k]['uz']['values'][0]['value'], s(float(k.split('_')[1])))
