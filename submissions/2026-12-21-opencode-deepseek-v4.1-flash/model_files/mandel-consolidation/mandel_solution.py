import numpy as np
from scipy.optimize import brentq
import json

# exact semi-analytical Mandel solution (incompressible constituents)
E=10000.0; nu=0.2
G=E/(2*(1+nu)); lam=E*nu/((1+nu)*(1-2*nu)); A=lam+2*G
beta=2*G/A; Eeff=E/(1-nu**2)
k=1e-8; gw=9.81; D=k/gw; c=A*D
a=1.0; q=100.0; m=1-2*nu; p0=q/2.0
ratio=(1+m)/m

roots=[]
for j in range(100):
    lo=j*np.pi+1e-12; hi=j*np.pi+np.pi/2-1e-12
    roots.append(brentq(lambda y: np.tan(y)/y-ratio, lo, hi, xtol=1e-14, rtol=1e-15))
roots=np.array(roots)

def mode_coeff(x, y, for_avg=False):
    cosy=np.cos(y); sec=np.cos(y*x/a)/cosy
    A0=(1.0-sec) if not for_avg else (1.0-np.tan(y)/y)
    tany=np.tan(y); secy=1.0/cosy
    Bs = m*(y*secy**2 - tany)/y**3 * a**2/(2*c)
    sj = -c*y*y/a**2
    return (1+m)*p0/sj * A0 / Bs

def p_exact(x,t,nmax=60):
    s=0.0
    for j in range(nmax):
        y=roots[j]
        s += mode_coeff(x,y)*np.exp(-c*y*y/a**2*t)
    return s

def P_exact(t,nmax=60):
    s=0.0
    for j in range(nmax):
        y=roots[j]
        s += mode_coeff(0.0,y,for_avg=True)*np.exp(-c*y*y/a**2*t)
    return s

def e_exact(t,nmax=60):
    return (q-beta*P_exact(t,nmax))/Eeff

if __name__=='__main__':
    for t in [3600.0,86400.0]:
        print('t',t,'pc',p_exact(0,t),'P',P_exact(t),'e',e_exact(t))
    # peak search
    ts=np.geomspace(1.0,86400.0,2000)
    vals=np.array([p_exact(0,t,20) for t in ts])
    im=np.argmax(vals)
    print('initial p(0,0+) ~', p_exact(0,1e-3,40), 'peak t=',ts[im],'h=',ts[im]/3600,'pc_peak=',vals[im])
    # values for plot time
    for h in [0.001,0.01,0.1,0.5,1,2,4,8,12,24]:
        t=h*3600
        print(f"{h:7.3f} h  pc={p_exact(0,t):9.4f}  P={P_exact(t):9.4f}  e={e_exact(t):10.7f}")
