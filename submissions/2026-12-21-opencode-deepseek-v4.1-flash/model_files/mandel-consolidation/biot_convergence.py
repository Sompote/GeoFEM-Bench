import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu, spsolve
from skfem import (MeshTri, Basis, ElementTriP2, ElementTriP1, ElementVector,
                   BilinearForm, asm)
from skfem.helpers import grad, div, dot
from skfem.models.elasticity import linear_elasticity
import time

E = 10000.0; nu = 0.2; k_perm = 1.0e-8; gw = 9.81
D = k_perm / gw
G = E / (2*(1+nu)); lam = E*nu/((1+nu)*(1-2*nu))
Fq = 100.0  # quarter top force kN/m

def build(nx, ny):
    m = MeshTri.init_tensor(np.linspace(0,1,nx+1), np.linspace(0,1,ny+1))
    bu = Basis(m, ElementVector(ElementTriP2()), intorder=4)
    bp = Basis(m, ElementTriP1(), intorder=4)
    Nu, Np = bu.N, bp.N
    K = asm(linear_elasticity(lam, G), bu)
    @BilinearForm
    def coupling(u, v, w):
        return u * div(v)
    B = asm(coupling, bp, bu)
    if B.shape == (Np, Nu):
        B = B.T
    assert B.shape == (Nu, Np)
    @BilinearForm
    def gradform(u, v, w):
        return D * dot(grad(u), grad(v))
    S = asm(gradform, bp)
    return m, bu, bp, K.tocsc(), B.tocsc(), S.tocsc()

def comp_dofs(bu, facets, comp):
    d = bu.get_dofs(facets=facets)
    key = f"u^{comp}"
    out=[]
    for grp in (d.nodal, d.facet, d.edge, d.interior):
        if key in grp: out.append(grp[key])
    return np.concatenate(out).astype(np.int64) if out else np.array([],dtype=np.int64)

def make_transform(m, bu, bp):
    Nu, Np = bu.N, bp.N
    fx0 = m.facets_satisfying(lambda x: np.isclose(x[0],0.0))
    fy0 = m.facets_satisfying(lambda x: np.isclose(x[1],0.0))
    fy1 = m.facets_satisfying(lambda x: np.isclose(x[1],1.0))
    fx1 = m.facets_satisfying(lambda x: np.isclose(x[0],1.0))
    ux_fix = comp_dofs(bu, fx0, 1)
    uy_fix = comp_dofs(bu, fy0, 2)
    uy_top = comp_dofs(bu, fy1, 2)
    p_fix = np.unique(bp.get_dofs(facets=fx1).all().astype(np.int64))
    fixed_u = np.unique(np.concatenate([ux_fix, uy_fix]))
    fixed_u_set = set(fixed_u.tolist())
    top_set = set(uy_top.tolist())
    p_fix_set = set(p_fix.tolist())
    rows=[]; cols=[]; data=[]
    red=0; mapu=-np.ones(Nu,dtype=np.int64)
    for i in range(Nu):
        if i in fixed_u_set or i in top_set: continue
        mapu[i]=red; red+=1
    master = red if len(uy_top)>0 else -1
    if master>=0: red+=1
    for i in range(Nu):
        if mapu[i]>=0:
            rows.append(i); cols.append(mapu[i]); data.append(1.0)
    for i in uy_top:
        rows.append(i); cols.append(master); data.append(1.0)
    mapp=-np.ones(Np,dtype=np.int64)
    for j in range(Np):
        if j in p_fix_set: continue
        mapp[j]=red; rows.append(Nu+j); cols.append(red); data.append(1.0); red+=1
    T=sp.coo_matrix((data,(rows,cols)),shape=(Nu+Np,red)).tocsc()
    return T, master, mapu, mapp

def run(nx, ny, dt, method='CN', times=(3600.0,86400.0), verbose=False, save_fields=False):
    t0=time.time()
    m,bu,bp,K,B,S = build(nx,ny)
    T,master,mapu,mapp = make_transform(m,bu,bp)
    Nu,Np=bu.N,bp.N
    Nred=T.shape[1]
    # initial undrained solve
    A0=sp.bmat([[K,-B],[B.T,sp.csc_matrix((Np,Np))]],format='csc')
    A0r=(T.T@A0@T).tocsc()
    br0=np.zeros(Nred)
    br0[master]=-Fq
    Xr=spsolve(A0r,br0)
    Xf=T@Xr; U=Xf[:Nu]; P=Xf[Nu:]
    # precompute constant matrices projected
    # For uniform dt, Ar constant
    if method=='BE':
        A=sp.bmat([[K,-B],[B.T/dt,S]],format='csc')
        Ar=(T.T@A@T).tocsc()
    else:
        A=sp.bmat([[K,-B],[B.T/dt,0.5*S]],format='csc')
        Ar=(T.T@A@T).tocsc()
    lu=splu(Ar)
    # check times divisible
    t=0.0; results={}
    fields={}
    nsteps=int(round(times[-1]/dt))
    for it in range(nsteps):
        # full rhs
        bfull=np.zeros(Nu+Np)
        if method=='BE':
            bfull[Nu:] = (B.T@U)/dt
        else:
            bfull[Nu:] = (B.T@U)/dt - 0.5*(S@P)
        br=T.T@bfull
        br[master]+=-Fq
        Xr=lu.solve(br)
        Xf=T@Xr; U=Xf[:Nu]; P=Xf[Nu:]
        t=(it+1)*dt
        for tt in times:
            if abs(t-tt)<1e-6:
                vals=bp.probes(np.array([[0.0],[0.0]]))
                pc=float((vals@P)[0])
                strain=-Xr[master]/1.0
                results[tt]=(pc,strain)
                if save_fields:
                    fields[tt]=(U.copy(),P.copy())
                if verbose:
                    print(f"nx={nx} {method} dt={dt}: t={tt:.0f} pc={pc:.6f} strain={strain:.9f} [{time.time()-t0:.1f}s]")
    return results, (m,bu,bp,K,B,S,T,master,fields)

if __name__=='__main__':
    import json, sys
    # quick convergence CN dt=300 meshes 8,16,24,32
    for nx in [8,16,24,32]:
        r,_=run(nx,nx,300.0,'CN',verbose=True)
    print('--- time convergence nx=24')
    for dt in [1200.0,600.0,300.0]:
        r,_=run(24,24,dt,'CN',verbose=True)
