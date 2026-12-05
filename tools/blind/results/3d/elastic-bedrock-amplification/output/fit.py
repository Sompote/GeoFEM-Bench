import json,sys,numpy as np
def fit(fn,f,w=(8,12)):
    d=json.load(open(fn));t=np.array(d['t']);s=(t>=w[0])&(t<=w[1])
    A=np.c_[np.sin(2*np.pi*f*t[s]),np.cos(2*np.pi*f*t[s]),np.ones(s.sum())]
    out=[]
    for a in [np.array(d['input_x'])]+[np.array(m['a_x']) for m in d['monitors']]:
        c=np.linalg.lstsq(A,a[s],rcond=None)[0]; out.append(np.hypot(c[0],c[1]))
    return out  # input, surface, base, mid
if __name__=='__main__':
    for fn,f in [(sys.argv[i],float(sys.argv[i+1])) for i in range(1,len(sys.argv),2)]:
        for w in [(4,8),(8,12)]:
            r=fit(fn,f,w); print(fn,f,w,'input %.4f surf %.4f base %.4f mid %.4f  AF %.4f'%(*r,r[1]/r[0]))
