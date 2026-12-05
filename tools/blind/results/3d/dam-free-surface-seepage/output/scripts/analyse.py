import json, sys, numpy as np
from mcp import Tellus
K=1e-6
out={}
t=Tellus(); t.call('open_project',path='../dam.tellus3d')
for es in [1.0,0.5,0.25]:
    t.call('set_mesh',element_size=es)
    r=t.call('calculate',on='local'); mesh=r['mesh']
    d=es/2
    xs=np.round(np.arange(0,10+1e-9,d),6); zs=np.round(np.arange(0,10+1e-9,d),6)
    pts=[[float(x),0.0,float(z)] for x in xs for z in zs]
    H=np.zeros(len(pts)); off=0; snapped=0
    for i in range(0,len(pts),400):
        res=t.call('get_results',phase=1,quantity='groundwater_head',points=pts[i:i+400])
        for j,v in enumerate(res['values']):
            H[i+j]=v['value']
            if max(abs(a-b) for a,b in zip(v['at'],v['node']))>1e-6: snapped+=1
    H=H.reshape(len(xs),len(zs))
    Z=np.tile(zs,(len(xs),1))
    dhdx=np.gradient(H,d,axis=0)
    sat=(H>=Z-1e-9)
    w=np.full(len(zs),d); w[0]=w[-1]=d/2
    q_tot=-(K*dhdx*w).sum(axis=1)
    q_sat=-(K*dhdx*sat*w).sum(axis=1)
    # phreatic level per section
    phr=[]
    for k in range(len(xs)):
        s=H[k]-zs; idx=np.where(s<0)[0]
        if len(idx)==0: phr.append(10.0); continue
        j=idx[0]; phr.append(float(zs[j-1]+d*s[j-1]/(s[j-1]-s[j])) if j>0 else 0.0)
    out[es]=dict(mesh=mesh,snapped=snapped,x=xs.tolist(),q_tot=q_tot.tolist(),q_sat=q_sat.tolist(),phreatic=phr,
                 H_out=H[-1].tolist())
    mid=(xs>=1.5)&(xs<=8.5)
    print(es,mesh,'snapped',snapped,'q_tot mid mean %.4e  q_sat mean %.4e'%(q_tot[mid].mean(),q_sat[mid].mean()),
          'range tot %.3e..%.3e'%(q_tot[mid].min(),q_tot[mid].max()),flush=True)
    print(' x  q_tot  q_sat phreatic'); 
    for k in range(0,len(xs),max(1,int(1/d))): print('%5.2f %.4e %.4e %.3f'%(xs[k],q_tot[k],q_sat[k],phr[k]))
json.dump(out,open('../results.json','w'),indent=1)
