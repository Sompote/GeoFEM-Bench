"""Convert the Tellus3D fixed-drawdown (Dirichlet) well response into the constant-rate response
by Duhamel superposition.  Input: excess pore pressure profiles along y=0, z=-6 (mid-aquifer)
for every phase of a run with a step suction of 10 kPa (1 m head) at the well line."""
import json,sys,numpy as np
GW=10.0; SS=1e-5; B=10.0; Q=0.005
data=json.load(open(sys.argv[1]))
t=np.loadtxt(sys.argv[2])                 # phase end times, s
epp=data['Excess pore pressure']
names=[f"C{i+1:02d}" for i in range(len(t))]
F=[];G=[];prof={}
for n in names:
    a=np.array(epp[n]); a=a[a[:,1]==0]; a=a[np.argsort(a[:,0])]
    r=a[:,0]; s=a[:,3]/GW                  # drawdown head for 1 m well drawdown
    prof[n]=(r,s)
    # stored-water volume released (quarter model x4 = full), storage Ss*b
    Vq=np.trapezoid(SS*B*s*(np.pi/2)*r,r)
    F.append(4*Vq); G.append(np.interp(20.0,r,s))
F=np.array(F);G=np.array(G)
def interp_log(tt,T,Y):
    tt=np.atleast_1d(tt); out=np.zeros_like(tt,dtype=float)
    m=tt>0
    out[m]=np.interp(np.log(tt[m]),np.log(T),Y)
    lo=m&(tt<T[0]); out[lo]=Y[0]*tt[lo]/T[0]   # linear-in-time start below the first phase
    return out
def solve(tc):
    """steps at tau_0=0, tau_j=tc[j-1]; collocate V(tc[n])=Q tc[n]"""
    tau=np.r_[0,tc[:-1]]; dh=np.zeros(len(tc))
    for n in range(len(tc)):
        lags=tc[n]-tau[:n+1]
        Fl=interp_log(lags,t,F)
        rest=np.dot(dh[:n],Fl[:n]) if n else 0.0
        dh[n]=(Q*tc[n]-rest)/Fl[n]
    return tau,dh
def s20_at(T,tau,dh):
    lags=T-tau; m=lags>0
    Gl=interp_log(lags[m],t,G); Gl=np.nan_to_num(Gl)
    return np.dot(dh[m],Gl)
res={}
for label,tc in [("grid",t[1:]),("grid/2",t[1::2]),("fine",np.geomspace(t[1],t[-1],120))]:
    tau,dh=solve(tc)
    res[label]=(s20_at(3600.,tau,dh),s20_at(86400.,tau,dh),np.cumsum(dh))
    print(f"{label:7s} s20(1h)={res[label][0]:.4f} m  s20(1d)={res[label][1]:.4f} m   h_well(1h)~{np.interp(3600,tau,np.cumsum(dh)):.3f} h_well(1d)~{np.interp(86400,tau,np.cumsum(dh)):.3f}")
# volume check vs surface settlement
if 'Vertical displacement u_z' in data:
    for n,d in data['Vertical displacement u_z'].items():
        a=np.array(d); a=a[a[:,1]==0]; a=a[np.argsort(a[:,0])]
        Vs=4*np.trapezoid(-a[:,3]*(np.pi/2)*a[:,0],a[:,0])
        print(n,'V from storage',F[names.index(n)],'V from surface settlement',Vs)
np.savetxt(sys.argv[3],np.c_[t,F,G],header='t_s  V_full_m3_per_m_drawdown  s20_per_m_drawdown')
