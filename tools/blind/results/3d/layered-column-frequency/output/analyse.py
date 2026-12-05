import json,sys,numpy as np
d=json.load(open(sys.argv[1]));t=np.array(d['t']);dt=t[1]-t[0]
a=np.array(d['monitors'][0]['a_x']);ab=np.array(d['input_x'])*9.81 if max(abs(np.array(d['input_x'])))<0.05 else np.array(d['input_x'])
rel=a-np.array(d['monitors'][2]['a_x'])
# free vibration part t>1.2 s (pulse ended), Hann window, zero-padded FFT
m=t>1.2; x=rel[m]*np.hanning(m.sum()); N=2**20
F=np.abs(np.fft.rfft(x,N)); f=np.fft.rfftfreq(N,dt)
def peaks(lo,hi):
    s=(f>lo)&(f<hi); i=np.argmax(F*s); return f[i]
p1=peaks(1,4); p2=peaks(4,7); p3=peaks(8,13)
# transfer function surface/base over full record
Fs=np.abs(np.fft.rfft(a,N)); Fb=np.abs(np.fft.rfft(np.array(d['monitors'][2]['a_x']),N))
s=(f>1)&(f<4); tf=Fs/np.maximum(Fb,1e-12); i=np.argmax(tf*s)
print(f"free-vibration FFT peaks: {p1:.4f} {p2:.4f} {p3:.4f} Hz; TF peak f1={f[i]:.4f} Hz")
json.dump({"f1_fft":p1,"f2":p2,"f3":p3,"f1_tf":f[i]},open(sys.argv[1].replace('.json','_res.json'),'w'))
if len(sys.argv)>2:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(7,6))
    ax[0].plot(t,a,lw=.8,label='surface');ax[0].plot(t,d['monitors'][2]['a_x'],lw=.8,label='base (input)');ax[0].set_xlabel('t [s]');ax[0].set_ylabel('a_x [m/s²]');ax[0].legend()
    ss=f<12;ax[1].plot(f[ss],F[ss]/F[ss].max(),label='FE free vibration spectrum (h=1 m)')
    for fe,l in zip([2.8164,5.0,10.9916],['exact f1,f2,f3','','']): ax[1].axvline(fe,color='k',ls='--',lw=.7,label=l if l else None)
    ax[1].set_xlabel('f [Hz]');ax[1].set_ylabel('normalised amplitude');ax[1].legend()
    plt.tight_layout();plt.savefig(sys.argv[2],dpi=120)
