import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(7,3.5))
for f,l in [('dyn_h1.json.npz','h=1.0 m, dt=2.5 ms'),('dyn_h05.json.npz','h=0.5 m, dt=2.5 ms'),('dyn_h1_dt00125.json.npz','h=1.0 m, dt=1.25 ms')]:
    d=np.load(f); m=d['F']<15; ax.plot(d['F'][m],d['H'][m]/d['H'][m].max(),label=l,lw=1)
for n in (1,2,3): ax.axvline((2*n-1)*250/120,color='k',ls=':',lw=0.8)
ax.set_xlabel('Frequency (Hz)'); ax.set_ylabel('|FFT surface a_x| (normalised)'); ax.set_yscale('log'); ax.set_ylim(1e-4,1.5); ax.legend(fontsize=8); ax.set_title('Surface acceleration spectrum (dotted: (2n-1)Vs/4H)')
fig.tight_layout(); fig.savefig('spectrum.png',dpi=120)
