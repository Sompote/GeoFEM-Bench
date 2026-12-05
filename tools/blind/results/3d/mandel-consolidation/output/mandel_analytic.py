import numpy as np
from scipy.optimize import brentq
E,nu,k,gw,a,F=10000,0.2,1e-8,9.81,1.0,200.0
G=E/2/(1+nu)
def sol(nuu,B,t,x=0):
    c=2*k*B**2*G*(1-nu)*(1+nuu)**2/(9*gw*(1-nuu)*(nuu-nu))
    A=(1-nu)/(nuu-nu)
    roots=[brentq(lambda b: np.tan(b)-A*b, (n-0.5)*np.pi+1e-9,(n+0.5)*np.pi-1e-9) if n>0 else None for n in range(0,400)]
    roots=[brentq(lambda b: np.tan(b)-A*b,1e-6,np.pi/2-1e-9)]+[brentq(lambda b: np.tan(b)-A*b,(n-0.5)*np.pi+1e-9,(n+0.5)*np.pi-1e-9) for n in range(1,400)] if A>1 else None
    s=sum(np.sin(b)/(b-np.sin(b)*np.cos(b))*(np.cos(b*x/a)-np.cos(b))*np.exp(-b*b*c*t/a**2) for b in roots)
    p=2*F*B*(1+nuu)/(3*a)*s
    # vertical displacement at top (height 2a? here uy = ... ) strain
    s2=sum(np.sin(b)*np.cos(b)/(b-np.sin(b)*np.cos(b))*np.exp(-b*b*c*t/a**2) for b in roots)
    eps=F/(2*G*a)*((1-nu)/2 - (1-nuu)*s2)   # vertical strain, compression +
    return p,eps,c
for nuu,B in [(0.5,1.0),(0.495,3*(0.495-nu)/((1-2*nu)*(1+0.495)))]:
    for th in [1e-6,1,24]:
        print(nuu,round(B,4),th, sol(nuu,B,th*3600))
