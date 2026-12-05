# Steady-state amplitude by least-squares sine fit (a sin wt + b cos wt + c) over t >= t0
import json,sys,numpy as np
def amp(t,a,f,t0):
    m=t>=t0; w=2*np.pi*f
    A=np.c_[np.sin(w*t[m]),np.cos(w*t[m]),np.ones(m.sum())]
    c=np.linalg.lstsq(A,a[m],rcond=None)[0]; return np.hypot(c[0],c[1])
for tag,f in [('1p0',1.0),('2p5',2.5),('4p0',4.0)]:
    for fn in sys.argv[1:]:
        if tag not in fn: continue
        d=json.load(open(fn)); t=np.array(d['t'])
        s=np.array(d['monitors'][0]['a_x']); b=np.array(d['monitors'][1]['a_x'])
        print(fn,f,'dt',t[1]-t[0],[round(amp(t,s,f,t0)/amp(t,b,f,t0),4) for t0 in (6,8,10)])
