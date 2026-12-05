import numpy as np
cv=1e-9*2000/9.81*365.25*86400; H=10; tc=1.0; sinf=0.5
def U_ramp(T):  # Terzaghi average degree under ramp (Olson), T=cv t/H^2
    m=(2*np.arange(2000)+1)*np.pi/2
    return T - 2*np.sum((1-np.exp(-m**2*T))/m**4)
def s(t):
    Tc=cv*tc/H**2; T=cv*t/H**2
    if t<=tc: return sinf/Tc*U_ramp(T)
    return sinf/Tc*(U_ramp(T)-U_ramp(T-Tc))
print("cv m2/yr",cv)
for t in [0.25,0.5,0.75,1,1.5,2,3]: print(t, round(s(t),5))
