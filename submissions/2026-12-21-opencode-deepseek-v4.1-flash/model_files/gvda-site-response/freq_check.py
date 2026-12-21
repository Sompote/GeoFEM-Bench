import numpy as np, sys
sys.path.insert(0,'output')
from site_response_fe import load_profile, build_mesh, assemble, rayleigh_coeffs, G0
from scipy.linalg import eigh

hmax=0.25
layers=load_profile()
elems,z=build_mesh(layers,hmax)
K,M=assemble(elems)
N=len(elems)
lam,phi=eigh(K,M)
freqs=np.sqrt(np.maximum(lam,0))/(2*np.pi)
alpha,beta=rayleigh_coeffs(1.64,8.2,0.02)
# mass-normalized modes: phi^T M phi = I from eigh
ones=np.ones(N)
Gamma=phi.T@(M@ones)
phi_surf=phi[0,:]  # node 0 is surface in our ordering
zeta=0.5*(alpha/ (2*np.pi*freqs) + beta*2*np.pi*freqs)  # wait: damping ratio formula
# damping ratio: 2*zeta_i*omega_i = alpha + beta*omega_i^2 -> zeta=(alpha+beta*w^2)/(2w)
w=2*np.pi*freqs
zeta=(alpha+beta*w**2)/(2*w)

for comp in ['E','N']:
    a=np.loadtxt(f'data/gvda2016_d050m_{comp}_22-47s.txt')*G0
    nt=len(a); dt=0.005
    nfft=1<<17  # 131072 -> df=1/(655.36)=0.001526 Hz, T=655 s
    A=np.fft.rfft(a,n=nfft)
    fgrid=np.fft.rfftfreq(nfft,dt)
    wg=2*np.pi*fgrid
    # compute H(w) via modal sum; loop over frequencies in chunks
    H=np.ones(len(wg),dtype=complex)
    for i in range(N):
        denom = lam[i] - wg**2 + 1j*wg*(alpha+beta*lam[i])
        # avoid division by zero at w=0 where denom=lam[i] nonzero anyway
        H += wg**2 * (phi_surf[i]*Gamma[i]) / denom
    # response surface accel (exclude padding? return full)
    As=A*H
    asurf=np.fft.irfft(As,n=nfft)[:nt]/G0
    pga=np.max(np.abs(asurf))
    print(comp,'freq-domain FE modal PGA=',pga, 'at t=',np.argmax(np.abs(asurf))*dt)
    np.save(f'output/surf_freq_{comp}.npy',asurf)
    # compare with newmark h=0.25 dt=0.005 stored
    d=np.load('output/site_response_h0.25.npz')
    nb=d[comp]/G0 if d[comp].max()>1 else d[comp]
    # stored surface_g is already in g
    nb=d[comp]
    print('  newmark PGA=',np.max(np.abs(nb)),'max abs diff time hist(g)=',np.max(np.abs(nb-asurf)),'rms diff=',np.sqrt(np.mean((nb-asurf)**2)))
