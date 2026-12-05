"""Constant-rate response from the Tellus3D step-drawdown response, piecewise-linear well head.
F(t): pumped volume (full well) for unit step head drop at the well; G(t): drawdown at r=20 m.
h_w(t) = sum_k a_k (t-tau_k)_+ ; V(t)=sum a_k RF(t-tau_k), RF(x)=int_0^x F ; s20 = sum a_k RG(t-tau_k).
Collocation: V(tau_{k+1}) = Q tau_{k+1}."""
import sys,numpy as np
Q=0.005
t,F,G=np.loadtxt(sys.argv[1],unpack=True)
# fine table of F,G (log interpolation, linear-in-time start below the first phase)
x=np.r_[0,np.geomspace(t[0]*1e-3,t[-1],6000)]
def li(Y):
    y=np.interp(np.log(np.maximum(x,1e-30)),np.log(t),Y); m=x<t[0]; y[m]=Y[0]*x[m]/t[0]; return y
Fx,Gx=li(F),li(G)
RF=np.r_[0,np.cumsum(0.5*(Fx[1:]+Fx[:-1])*np.diff(x))]
RG=np.r_[0,np.cumsum(0.5*(Gx[1:]+Gx[:-1])*np.diff(x))]
rf=lambda u: np.interp(u,x,RF,left=0); rg=lambda u: np.interp(u,x,RG,left=0)
def run(tau):
    a=np.zeros(len(tau)-1)
    for k in range(len(tau)-1):
        tc=tau[k+1]
        rest=sum(a[j]*rf(tc-tau[j]) for j in range(k))
        a[k]=(Q*tc-rest)/rf(tc-tau[k])
    s=lambda T: sum(a[j]*rg(T-tau[j]) for j in range(len(a)))
    hw=lambda T: sum(a[j]*max(T-tau[j],0) for j in range(len(a)))
    return s(3600.),s(86400.),hw(3600.),hw(86400.),a
out=[]
for n in [30,45,60,90,150]:
    tau=np.r_[0,np.geomspace(t[0],t[-1],n)]
    s1,s2,h1,h2,a=run(tau)
    print(f"n={n:4d} s20(1h)={s1:.4f} s20(1d)={s2:.4f}  hw(1h)={h1:.3f} hw(1d)={h2:.3f}  slope sign changes={np.sum(np.diff(np.sign(np.cumsum(a)))!=0)}")
    out.append((n,s1,s2))
np.savetxt(sys.argv[2],out,header='n_nodes s20_1h s20_1d')
