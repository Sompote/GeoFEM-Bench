import json,sys,numpy as np
from scipy.integrate import cumulative_trapezoid as ct
d=json.load(open(sys.argv[1])); t=np.array(d['t'])
def peak(t,y):
    i=np.argmax(np.abs(y)); 
    if 0<i<len(y)-1:
        a,b,c=y[i-1],y[i],y[i+1]; den=a-2*b+c; dx=0.5*(a-c)/den if den!=0 else 0
    else: dx=0
    return t[i]+dx*(t[1]-t[0]), y[i]
res={}
for m in d['monitors']:
    x=m['node'][0]
    az=np.array(m['a_z']); vz=ct(az,t,initial=0); uz=ct(vz,t,initial=0)
    res[x]={k:peak(t,s) for k,s in [('a_z',az),('v_z',vz),('u_z',uz)]}
    res[x]['ser']=(az,vz,uz)
    print(f"x={x:6.2f}", {k:(round(v[0],5),f'{v[1]:.3e}') for k,v in res[x].items() if k!='ser'})
xs=sorted(res); x1=min(xs,key=lambda x:abs(x-20)); x2=min(xs,key=lambda x:abs(x-40))
out={}
for k in ['a_z','v_z','u_z']:
    v=(x2-x1)/(res[x2][k][0]-res[x1][k][0]); out[k]=v; print(k,'VR=',round(v,2))
# cross-correlation of u_z
dt=t[1]-t[0]
for j,k in enumerate(['a_z','v_z','u_z']):
    a=res[x1]['ser'][j]; b=res[x2]['ser'][j]
    tf=np.linspace(0,t[-1],len(t)*20); A=np.interp(tf,t,a); B=np.interp(tf,t,b)
    c=np.correlate(B,A,'full'); lag=(np.argmax(c)-(len(A)-1))*(tf[1]-tf[0])
    print('xcorr',k,'VR=',round((x2-x1)/lag,2))
json.dump({'x1':x1,'x2':x2,'peaks':{str(x):{k:v for k,v in r.items() if k!='ser'} for x,r in res.items()},'VR':out},open(sys.argv[1].replace('.json','_res.json'),'w'),indent=1)
