"""Regularised deconvolution: find a smooth, non-decreasing piecewise-linear well head h_w(t)
(nodes at the phase end times) such that the pumped volume V(t)=int h_w'(tau) F(t-tau) dtau = Q t,
F = Tellus3D volume response to a unit step head drop at the well.  Also gives the superposed
drawdown at r=20 m (preliminary) and writes the vacuum schedule (kPa) per phase."""
import sys,numpy as np
from scipy.optimize import lsq_linear
Q=0.005; GW=10.0
t,F,G=np.loadtxt(sys.argv[1],unpack=True)
lam=float(sys.argv[3]) if len(sys.argv)>3 else 1e-3
x=np.r_[0,np.geomspace(t[0]*1e-3,t[-1]*1.01,8000)]
def li(Y):
    y=np.interp(np.log(np.maximum(x,1e-30)),np.log(t),Y); m=x<t[0]; y[m]=Y[0]*x[m]/t[0]; return y
RF=np.r_[0,np.cumsum(0.5*(li(F)[1:]+li(F)[:-1])*np.diff(x))]
RG=np.r_[0,np.cumsum(0.5*(li(G)[1:]+li(G)[:-1])*np.diff(x))]
rf=lambda u: np.interp(u,x,RF,left=0); rg=lambda u: np.interp(u,x,RG,left=0)
tau=np.r_[0,t]; K=len(t); dtau=np.diff(tau)
def mat(T,R):
    T=np.atleast_1d(T)[:,None]
    return R(T-tau[None,:-1])-R(T-tau[None,1:])
tc=np.geomspace(3*t[0],t[-1],300)
A=mat(tc,rf)/(Q*tc[:,None]); b=np.ones(len(tc))
Lh=np.tril(np.ones((K,K)))*dtau[None,:]          # h = Lh @ s
lt=np.log(t)
D=np.zeros((K-2,K))
for i in range(K-2):
    h1,h2=lt[i+1]-lt[i],lt[i+2]-lt[i+1]
    D[i,i]=2/(h1*(h1+h2)); D[i,i+1]=-2/(h1*h2); D[i,i+2]=2/(h2*(h1+h2))
M=np.vstack([A,lam*D@Lh]); rhs=np.r_[b,np.zeros(K-2)]
sol=lsq_linear(M,rhs,bounds=(0,np.inf),lsmr_tol='auto',max_iter=5000)
s=sol.x; h=Lh@s
res=A@s-1
s20=lambda T: float(mat(T,rg)@s)
print(f"lam={lam:g}: max|V/Qt-1|={np.abs(res).max():.4f}  s20(1h)={s20(3600.):.4f}  s20(1d)={s20(86400.):.4f}  hw(1h)={np.interp(3600,t,h):.3f} hw(1d)={np.interp(86400,t,h):.3f}")
if len(sys.argv)>2:
    np.savetxt(sys.argv[2],np.c_[t,h,h*GW],header='t_s  h_well_m  vacuum_kPa')
