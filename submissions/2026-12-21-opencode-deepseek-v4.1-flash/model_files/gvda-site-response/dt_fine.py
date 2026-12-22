import numpy as np, sys
sys.path.insert(0,'output')
from site_response_fe import load_profile, build_mesh, assemble, rayleigh_coeffs, newmark, G0
from scipy.interpolate import CubicSpline, interp1d
layers=load_profile(); elems,z=build_mesh(layers,0.125); K,M=assemble(elems)
alpha,beta=rayleigh_coeffs(1.64,8.2,0.02); C=alpha*M+beta*K
dt0=0.005; t0=np.arange(5001)*dt0
aE=np.loadtxt('data/gvda2016_d050m_E_22-47s.txt')*G0
aN=np.loadtxt('data/gvda2016_d050m_N_22-47s.txt')*G0
fE=np.load('output/surf_freq_E.npy'); fN=np.load('output/surf_freq_N.npy')
for dt in [0.00125,0.000625]:
    t1=np.arange(0,t0[-1]+1e-9,dt)
    step=int(round(dt0/dt))
    for name,fn in [('cubic',CubicSpline(t0,aE)),('linear',interp1d(t0,aE,kind='linear'))]:
        gE=fn(t1)
        hE=newmark(K,M,C,gE,dt)[:,0]/G0
        fnN=CubicSpline(t0,aN) if name=='cubic' else interp1d(t0,aN,kind='linear')
        gN=fnN(t1); hN=newmark(K,M,C,gN,dt)[:,0]/G0
        print('dt %.6f %-6s pgaE %.5f pgaN %.5f  maxdiff_freq E %.5f N %.5f'%(dt,name,np.max(np.abs(hE)),np.max(np.abs(hN)),np.max(np.abs(hE[::step]-fE)),np.max(np.abs(hN[::step]-fN))))
