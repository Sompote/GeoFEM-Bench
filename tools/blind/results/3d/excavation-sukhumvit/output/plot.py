import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
a=json.load(open('prof_h25.json')); b=json.load(open('prof_h325.json'))
d25=[-(f-w)*1000 for f,w in zip(a['ux_final'],a['ux_wall'])]
i=max(range(len(d25)),key=lambda k:d25[k]); print('h2.5 rel. to wall stage:',d25[i],-a['z'][i])
print('h2.5 total:',max(-u*1000 for u in a['ux_final']))
print('h3.25 total:',max(-u*1000 for u in b['ux_final']))
fig,ax=plt.subplots(figsize=(4.5,6))
ax.plot(d25,[-z for z in a['z']],'o-',label='h = 2.5 m (relative to wall stage)')
ax.plot([-u*1000 for u in b['ux_final']],[-z for z in b['z']],'s--',label='h = 3.25 m (total)')
for z,n in [(1.5,'roof'),(7.5,'access'),(12.5,'concourse'),(21,'base')]: ax.axhline(z,color='grey',lw=0.6,ls=':'); ax.text(1,z-0.3,n,fontsize=7,color='grey')
ax.invert_yaxis(); ax.set_xlabel('Wall deflection towards excavation (mm)'); ax.set_ylabel('Depth (m)')
ax.set_title('IN4 section, after final excavation'); ax.legend(fontsize=7); ax.grid(alpha=.3); fig.tight_layout(); fig.savefig('wall_deflection.png',dpi=150)
