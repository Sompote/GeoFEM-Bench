import numpy as np, radial1d as R
# replicate Tellus step schedule: phase ends, 2 equal implicit-Euler steps each
ends=[0.1,0.25,0.5,0.75,1,1.5,2,2.5,3,3.5,4,4.5,5,6,7,8,10,12,14,16,18,20]
import radial1d
def sched(S, nsub=2):
    times=[]; p=0
    for e in ends:
        for i in range(1,nsub+1): times.append(round(p+(e-p)*i/nsub,9))
        p=e
    # run with dt larger than any step so each requested time is one step
    o,h=R.run(S=S,times=times,dt0=100)
    return o
for S in (0,1/99000):
    for ns in (2,8):
        o=sched(S,ns); print(S,ns,round(o[5],4),round(o[20],4))
