import numpy as np, json, sys, time
sys.path.insert(0,'output')
from site_response_fe import load_profile, build_mesh, assemble, rayleigh_coeffs, newmark, G0
from scipy.linalg import eigh
from scipy.interpolate import CubicSpline
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

dt0=0.005
layers=load_profile()
hmax=0.125
elems,z=build_mesh(layers,hmax)
K,M=assemble(elems)
N=len(elems)
lam,phi=eigh(K,M)
fmodes=np.sqrt(np.maximum(lam,0))/(2*np.pi)
alpha,beta=rayleigh_coeffs(1.64,8.2,0.02)
C=alpha*M+beta*K

aE=np.loadtxt('data/gvda2016_d050m_E_22-47s.txt')
aN=np.loadtxt('data/gvda2016_d050m_N_22-47s.txt')
t0=np.arange(len(aE))*dt0

out={}
for comp,a in [('E',aE),('N',aN)]:
    # native dt=0.005
    h005=newmark(K,M,C,a*G0,dt0)[:,0]/G0
    # refined dt=0.000625 with cubic-spline resampling of the record
    dt=0.000625
    t1=np.arange(0,t0[-1]+1e-9,dt)
    g=CubicSpline(t0,a*G0)(t1)
    hfine=newmark(K,M,C,g,dt)[:,0]/G0
    idx=np.arange(0,len(t1),int(round(dt0/dt)))
    # verify idx matches t0
    assert len(idx)==len(h005) and np.allclose(t1[idx],t0)
    out[comp]=dict(pga_native=float(np.max(np.abs(h005))),
                   pga_fine=float(np.max(np.abs(hfine))),
                   pga_fine_at_native=float(np.max(np.abs(hfine[idx]))),
                   t_peak_fine=float(t1[np.argmax(np.abs(hfine))]),
                   h005=h005, hfine=hfine, t1=t1)
    print(comp, 'native PGA %.5f  fine PGA %.5f  (peak time %.3f s)'%(out[comp]['pga_native'],out[comp]['pga_fine'],out[comp]['t_peak_fine']))

# transfer function from FE modal system (base acceleration -> surface absolute acceleration)
w=2*np.pi*fmodes
ones=np.ones(N)
Gamma=phi.T@(M@ones)
phi_s=phi[0,:]
fgrid=np.linspace(0.02,15,3000); wg=2*np.pi*fgrid
H=np.ones(len(fgrid),dtype=complex)
for i in range(N):
    H += wg**2*(phi_s[i]*Gamma[i])/(lam[i]-wg**2+1j*wg*(alpha+beta*lam[i]))
magH=np.abs(H)

# time-domain plots
fig,axes=plt.subplots(2,1,figsize=(10,7),sharex=True)
for ax,comp in zip(axes,['E','N']):
    ax.plot(t0,out[comp]['h005'],'k-',lw=0.8,label='surface (dt=0.005 s FE)')
    ax.plot(t0,np.interp(t0,out[comp]['t1'],out[comp]['hfine']),'r--',lw=0.6,alpha=0.7,label='surface (refined)')
    ax.plot(t0,[aE,aN][0 if comp=='E' else 1],'b-',lw=0.5,alpha=0.5,label='input at 50 m')
    ax.set_ylabel('accel (g)'); ax.set_xlabel('time in 22-47 s window (s)')
    ax.set_title(f'{comp} component'); ax.legend(loc='upper right',fontsize=8); ax.grid(alpha=0.3)
plt.tight_layout(); plt.savefig('output/time_histories.png',dpi=150); plt.close()

# spectra and transfer function
fig,axes=plt.subplots(1,2,figsize=(12,4.5))
freq=np.fft.rfftfreq(len(aE),dt0)
for comp,a in [('E',aE),('N',aN)]:
    spec_in=np.abs(np.fft.rfft(a*np.hanning(len(a))))
    spec_out=np.abs(np.fft.rfft(out[comp]['h005']*np.hanning(len(a))))
    axes[0].semilogy(freq,spec_in+1e-8,label=f'{comp} input',alpha=0.6)
    axes[0].semilogy(freq,spec_out+1e-8,label=f'{comp} surface',alpha=0.8)
axes[0].set_xlim(0,20); axes[0].set_xlabel('frequency (Hz)'); axes[0].set_ylabel('Fourier amplitude (g s)')
axes[0].set_title('Windowed Fourier amplitude spectra (0-20 Hz)'); axes[0].legend(fontsize=7); axes[0].grid(alpha=0.3)
axes[1].semilogy(fgrid,magH,'k-')
axes[1].axvspan(1.64,8.2,color='orange',alpha=0.15,label='Rayleigh fit band 1.64-8.2 Hz')
axes[1].set_xlim(0,15); axes[1].set_ylim(0.5,100)
axes[1].set_xlabel('frequency (Hz)'); axes[1].set_ylabel('|surface / base acceleration|')
axes[1].set_title('Linear-elastic transfer function'); axes[1].legend(fontsize=8); axes[1].grid(alpha=0.3)
plt.tight_layout(); plt.savefig('output/spectra_transfer.png',dpi=150); plt.close()

summary=dict(mesh_elements=N, hmax=hmax, alpha=alpha, beta=beta,
             zeta_check=[alpha/(4*np.pi*1.64)+beta*np.pi*1.64,
                         alpha/(4*np.pi*8.2)+beta*np.pi*8.2],
             first_modes=list(np.round(fmodes[:6],4)),
             pga_native={c:out[c]['pga_native'] for c in ['E','N']},
             pga_fine={c:out[c]['pga_fine'] for c in ['E','N']},
             peak_time={c:out[c]['t_peak_fine'] for c in ['E','N']})
json.dump(summary,open('output/results_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2))
np.savez('output/final_histories.npz', t=t0, E_input=aE, N_input=aN,
         E_surface_005=out['E']['h005'], N_surface_005=out['N']['h005'],
         t_fine=out['E']['t1'], E_surface_fine=out['E']['hfine'], N_surface_fine=out['N']['hfine'])
