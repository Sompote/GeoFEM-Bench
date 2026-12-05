"""Independent check: 1D axisymmetric equal-strain (rigid plate) coupled radial consolidation,
linear FE in r (log-graded), implicit Euler in time. S = n/Kw storage (0 = incompressible)."""
import numpy as np, math, sys
def run(S=0.0, rw=0.025, rs=0.05, re=0.5, M=2000., kh=8.64e-5, ks=2.88e-5, gw=9.81, q=50.,
        times=(5,20), ne=400, dt0=1e-4, ndec=200):
    # mesh: log spacing, nodes at rs
    r1=np.geomspace(rw,rs,ne//4+1); r2=np.geomspace(rs,re,ne-ne//4+1)
    r=np.concatenate([r1,r2[1:]]); n=len(r)
    K=np.zeros((n,n)); C=np.zeros((n,n)); a=np.zeros(n)  # a: area weights (2*pi*r dr) consistent
    for e in range(n-1):
        ra,rb=r[e],r[e+1]; h=rb-ra; k= ks if rb<=rs+1e-12 else kh
        # integrals with weight r
        rm=(ra+rb)/2
        Ke=k/gw*rm/h*np.array([[1,-1],[-1,1]])
        # consistent "mass" with weight r
        Ce=h/12*np.array([[3*ra+rb, ra+rb],[ra+rb, ra+3*rb]])
        ae=h/6*np.array([2*ra+rb, ra+2*rb])
        idx=[e,e+1]
        K[np.ix_(idx,idx)]+=Ke; C[np.ix_(idx,idx)]+=Ce; a[idx]+=ae
    A=a.sum()
    # unknowns: u (n), eps (1). eqs: (a eps_dot) + S C u_dot + K u = 0 ; M eps + (a.u)/A = q
    N=n+1; Mm=np.zeros((N,N)); Kk=np.zeros((N,N)); f=np.zeros(N)
    Mm[:n,:n]=S*C; Mm[:n,n]=a
    Kk[:n,:n]=K; Kk[n,:n]=a/A; Kk[n,n]=M; f[n]=q
    # undrained initial: eps0 + S*u0 ... initial state from undrained: volume balance a*eps + S*C*u = 0 integrated, uniform u0
    # u0 uniform: eps*A + S*A*u0 = 0 -> eps = -S u0 ; M eps + u0 = q
    u0=q/(1-M*S) if S>0 else q
    # careful sign: compression eps>0 expels water: eps_dot*a  = -S C u_dot - K u ... use consistent sign
    # formulation: a*eps_dot - S*C*u_dot ... derive: storage: d(vol strain)/dt = -S du/dt - div(flow)? use: eps_dot = S*u_dot... see below
    x=np.zeros(N); 
    # Continuity (compression positive eps): eps_dot = S*(-u_dot)?  Fluid mass: -eps_dot + S u_dot = -(k/gw) lap u  -> a*eps_dot - S C u_dot - K u = 0
    Mm[:n,:n]=-S*C
    Kk[:n,:n]=-K
    # undrained: eps = S u0, M S u0 + u0 = q
    u0=q/(1+M*S); x[:n]=u0; x[n]=S*u0
    # BC: u(rw)=0 after t=0
    x[0]=0.0
    t=0.; out={}; tt=sorted(times); dt=dt0
    eps_inf=q/M
    hist=[(0.,x[n]/eps_inf)]
    ti=0
    while ti<len(tt):
        step=min(dt, tt[ti]-t)
        Lhs=Mm/step+Kk; rhs=Mm@x/step+f
        Lhs[0,:]=0; Lhs[0,0]=1; rhs[0]=0
        x=np.linalg.solve(Lhs,rhs); t+=step
        hist.append((t,x[n]/eps_inf))
        if abs(t-tt[ti])<1e-12: out[tt[ti]]=x[n]/eps_inf; ti+=1
        dt=min(dt*1.05, 0.05) if dt0<1 else dt
    return out, hist
def hansbo(t):
    n=20; s=2; kr=3; mu=math.log(n/s)+kr*math.log(s)-0.75
    ch=1e-9*2000/9.81*86400; Th=ch*t/1.0**2
    return 1-math.exp(-8*Th/mu)
if __name__=="__main__":
    T=(0.5,1,2,3,5,10,20,40,100)
    for S in (0.0, 1/99000.):
        o,_=run(S=S,times=T)
        print("S=",S, {k:round(v,4) for k,v in o.items()})
    print("Hansbo", {t:round(hansbo(t),4) for t in T})
    o2,_=run(S=0.0,times=T,ne=800); print("refined", {k:round(v,4) for k,v in o2.items()})
