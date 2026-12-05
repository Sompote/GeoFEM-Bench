import json,sys,numpy as np
d=json.load(open(sys.argv[1]));t=np.array(d['t']);dt=t[1]-t[0]
top=np.array(d['monitors'][0]['a_x']);base=np.array(d['monitors'][1]['a_x'])
n=2**18
F=np.fft.rfftfreq(n,dt);A=np.fft.rfft(top*np.hanning(len(top)),n);B=np.fft.rfft(base,n)
H=np.abs(A)
peaks=[]
for i in range(1,len(F)-1):
    if F[i]<15 and H[i]>H[i-1] and H[i]>H[i+1] and H[i]>0.05*H[(F<15)].max():
        # parabolic interpolation
        y0,y1,y2=np.log(H[i-1:i+2]);p=0.5*(y0-y2)/(y0-2*y1+y2);peaks.append(F[i]+p*(F[1]-F[0]))
print([round(p,4) for p in peaks])
np.savez(sys.argv[1]+'.npz',F=F,H=H,Hb=np.abs(B))
