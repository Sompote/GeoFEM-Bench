import numpy as np
k=2e-9;M=3000;gw=9.81;H=4;q=100
cv=k*M/gw
def U(T): 
    s=0
    for m in range(200):
        Mm=np.pi*(2*m+1)/2; s+=2/Mm**2*np.exp(-Mm**2*T)
    return 1-s
def u(z,T,u0=q):
    s=0
    for m in range(200):
        Mm=np.pi*(2*m+1)/2; s+=2*u0/Mm*np.sin(Mm*z/H)*np.exp(-Mm**2*T)
    return s
for yr in [0.25,1]:
    t=yr*365.25*86400;T=cv*t/H**2
    print(yr,T,U(T),U(T)*q*8/M,u(H,T))
