import numpy as np, json, sys, time
sys.path.insert(0,'output')
from site_response_fe import load_profile, build_mesh, assemble, rayleigh_coeffs, newmark, G0
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh

layers = load_profile()
aE = np.loadtxt('data/gvda2016_d050m_E_22-47s.txt')
aN = np.loadtxt('data/gvda2016_d050m_N_22-47s.txt')
dt0 = 0.005

print('%-6s %-5s %8s %8s %8s %8s' % ('hmax','dt','N','pga_E','pga_N','f1'))
res={}
for hmax in [1.0, 0.5, 0.25, 0.125]:
    elems,z=build_mesh(layers,hmax)
    K,M=assemble(elems)
    lam,_=eigh(K,M); f1=np.sqrt(lam[0])/(2*np.pi)
    alpha,beta=rayleigh_coeffs(1.64,8.2,0.02)
    C=alpha*M+beta*K
    # dt = 0.005
    for dt in [0.005, 0.0025]:
        if dt==dt0:
            gE,gN=aE*G0,aN*G0
        else:
            t0=np.arange(len(aE))*dt0
            t1=np.arange(0,t0[-1]+1e-9,dt)
            gE=CubicSpline(t0,aE*G0)(t1)
            gN=CubicSpline(t0,aN*G0)(t1)
        accE=newmark(K,M,C,gE,dt)[:,0]/G0
        accN=newmark(K,M,C,gN,dt)[:,0]/G0
        pE=np.max(np.abs(accE)); pN=np.max(np.abs(accN))
        res[(hmax,dt)]=(pE,pN,accE[::int(round(dt0/dt))] if dt!=dt0 else accE, accN[::int(round(dt0/dt))] if dt!=dt0 else accN)
        print('%-6.3f %-5.4f %8d %8.5f %8.5f %8.4f' % (hmax,dt,len(elems),pE,pN,f1))
np.save('output/conv_results.npy', res, allow_pickle=True)
