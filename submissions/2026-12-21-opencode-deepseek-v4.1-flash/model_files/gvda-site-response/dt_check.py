import numpy as np, sys
sys.path.insert(0,'output')
from site_response_fe import load_profile, build_mesh, assemble, rayleigh_coeffs, newmark, G0
from scipy.interpolate import CubicSpline
layers=load_profile(); elems,z=build_mesh(layers,0.125); K,M=assemble(elems)
alpha,beta=rayleigh_coeffs(1.64,8.2,0.02); C=alpha*M+beta*K
a0=np.loadtxt('data/gvda2016_d050m_E_22-47s.txt')*G0
aN=np.loadtxt('data/gvda2016_d050m_N_22-47s.txt')*G0
dt0=0.005; t0=np.arange(len(a0))*dt0
for dt in [0.005,0.0025,0.00125]:
    if dt==dt0: gE,gN=a0,aN
    else:
        t1=np.arange(0,t0[-1]+1e-9,dt)
        gE=CubicSpline(t0,a0)(t1); gN=CubicSpline(t0,aN)(t1)
    hE=newmark(K,M,C,gE,dt)[:,0]/G0
    hN=newmark(K,M,C,gN,dt)[:,0]/G0
    step=int(round(dt0/dt))
    # compare at coarse times
    fE=np.load('output/surf_freq_E.npy'); fN=np.load('output/surf_freq_N.npy')
    print('dt',dt,'pgaE',np.max(np.abs(hE)),'pgaN',np.max(np.abs(hN)),
          'maxdiff vs freq E',np.max(np.abs(hE[::step]-fE)),
          'N',np.max(np.abs(hN[::step]-fN)))
    if dt==0.00125:
        np.save('output/surf_dt00125_E.npy',hE)
        np.save('output/surf_dt00125_N.npy',hN)
# locate peak times
fE=np.load('output/surf_freq_E.npy'); fN=np.load('output/surf_freq_N.npy')
print('freq peak times', np.argmax(np.abs(fE))*dt0, np.argmax(np.abs(fN))*dt0)
i=np.argmax(np.abs(fE)); print('diff around E peak', np.max(np.abs(fE[::1][max(0,i-20):i+20]-np.load('output/site_response_h0.25.npz')['E'][max(0,i-20):i+20])))
d=np.abs(fE-np.load('output/site_response_h0.25.npz')['E']); print('max diff at', np.argmax(d)*dt0, d.max(), 'freq val there', fE[np.argmax(d)], 'nb', np.load('output/site_response_h0.25.npz')['E'][np.argmax(d)])
