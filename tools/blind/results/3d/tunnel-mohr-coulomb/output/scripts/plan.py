import json,sys,numpy as np
W=float(sys.argv[1]) if len(sys.argv)>1 else 0.25
d=float(sys.argv[2]) if len(sys.argv)>2 else 0.1
xs=list(np.arange(0,7.5,d))+list(np.arange(7.5,12,2.5*d))+list(np.arange(12,20,5*d))+list(np.arange(20,60,1.5))+[60]
xs=sorted(set(round(x,4) for x in xs))
poly=[[x,0] for x in xs]+[[x,W] for x in reversed(xs)]
print(json.dumps(poly))
print(len(xs),file=sys.stderr)
