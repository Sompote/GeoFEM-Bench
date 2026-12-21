import numpy as np
from scipy.linalg import eigh

rw=0.025; rs=0.05; R=0.5
Mmod=2000e3; gamma_w=9810.0; k0=1e-9; ks=k0/3; u0=50e3
c0=k0*Mmod/gamma_w; cs=ks*Mmod/gamma_w
beta = 2*rw**2/(R**2+rw**2)
print('beta',beta)

def assemble(N=2000):
    n1=max(10,N//8)
    r1=np.linspace(rw,rs,n1+1)
    x=np.linspace(0,1,max(10,N-n1)+1)[1:]
    a=2.5
    r2=rs+(R-rs)*(np.tanh(a*x)/np.tanh(a))
    r=np.concatenate([r1,r2])
    ne=len(r)-1; n=ne+1
    gp=np.array([-np.sqrt(3/5),0.0,np.sqrt(3/5)]); gw=np.array([5/9,8/9,5/9])
    M=np.zeros((n,n)); K=np.zeros((n,n)); l=np.zeros(n)
    for e in range(ne):
        a0,b0=r[e],r[e+1]; h=b0-a0; rm=0.5*(a0+b0)
        cc=cs if rm<rs else c0
        for xi,w in zip(gp,gw):
            rr=0.5*(a0+b0)+0.5*h*xi
            Nv=np.array([(1-xi)/2,(1+xi)/2]); dN=np.array([-1/h,1/h]); jac=h/2
            for i in range(2):
                l[e+i]+=w*jac*rr*Nv[i]
                for j in range(2):
                    M[e+i,e+j]+=w*jac*rr*Nv[i]*Nv[j]
                    K[e+i,e+j]+=w*jac*rr*cc*dN[i]*dN[j]
    area=0.5*(R**2-rw**2)
    return r,M,K,l,area

for beta_use in [0.0, beta]:
    r,M,K,l,area=assemble(2000)
    # restrict node0 Dirichlet
    Mr=M[1:,1:].copy(); Kr=K[1:,1:].copy(); lr=l[1:]
    if beta_use !=0:
        Mr = Mr + beta_use*np.outer(lr,lr)/area
    uinit=np.full(len(r)-1,u0)
    lam,V=eigh(Kr,Mr)
    a=V.T@(Mr@uinit)
    w=lr/area
    coeff=(w@V)*a
    print('beta_use',beta_use,'lam1',lam[0],'c1',coeff[0]/u0,'lam2',lam[1])
    for days in [5,20]:
        t=days*86400
        U=1-np.sum(coeff*np.exp(-lam*t))/u0
        print(days,U)
