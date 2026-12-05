import numpy as np
# MCC drained triaxial, NC from p0=200, lambda*=0.1, kappa*=0.02, M=1, nu=0.2 (small-strain, log volumetric law)
lam,kap,M,nu,p0=0.1,0.02,1.0,0.2,200.0
def curve(qmax=299.9,n=200000):
    q=np.linspace(0,qmax,n); p=p0+q/3
    pc=p+q**2/(M**2*p)
    ev=kap*np.log(p/p0)+(lam-kap)*np.log(pc/p0)
    # shear strain: elastic + plastic (associated flow): deps_q^p/deps_v^p = 2 eta / (M^2-eta^2)
    eta=q/p
    dpc=np.gradient(pc,q); devp=(lam-kap)*dpc/pc
    G=3*(1-2*nu)/(2*(1+nu))*p/kap
    deq=np.gradient(q,q)/(3*G)+devp*2*eta/(M**2-eta**2)
    eq=np.concatenate([[0],np.cumsum(0.5*(deq[1:]+deq[:-1])*np.diff(q))])
    ea=ev/3+eq
    return q,p,ev,eq,ea
if __name__=="__main__":
    q,p,ev,eq,ea=curve()
    for qq in [10,50,100,150,200,250,280,295,299,299.9]:
        i=np.argmin(abs(q-qq)); print(f"q={qq:6.1f} ev={ev[i]:.5f} ea={ea[i]:.4f} eq={eq[i]:.4f}")
    print("CS: q=300, ev=",lam*np.log(1.5)+(lam-kap)*np.log(2), (kap*np.log(1.5)+(lam-kap)*np.log(3)))
