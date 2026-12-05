import numpy as np
E=2000; k=1e-9; gw=9.81; H=10; q=100
cv=k*E/gw; yr=365.25*86400
def U(Tv): 
    m=(2*np.arange(2000)+1)*np.pi/2
    return 1-np.sum(2/m**2*np.exp(-m**2*Tv))
def u(z,Tv): # z from drained top
    m=(2*np.arange(2000)+1)*np.pi/2
    return q*np.sum(2/m*np.sin(m*z/H)*np.exp(-m**2*Tv))
for t in [0.5,1,2,5,10]:
    Tv=cv*t*yr/H**2
    print(t, round(Tv,5), 'S=%.5f'%(q*H/E*U(Tv)), 'u_base=%.3f'%u(H,Tv))
