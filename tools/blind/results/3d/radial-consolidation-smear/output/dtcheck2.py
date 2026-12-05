import numpy as np, radial1d as R, sys
def sched(ends,S,nsub=2):
    times=[]; p=0
    for e in ends:
        for i in range(1,nsub+1): times.append(round(p+(e-p)*i/nsub,9))
        p=e
    o,h=R.run(S=S,times=times,dt0=100); return o
A=[0.05,0.1,0.25,0.5]+[0.5*i for i in range(2,41)]
B=[0.025,0.05,0.1,0.25]+[0.25*i for i in range(2,81)]
for S in (0,1/99000):
    for nm,E in (("A",A),("B",B)):
        o=sched(E,S); print(nm,S,round(o[5],4),round(o[20],4))
print(len(A))
