# Independent 1D check: lumped shear-beam FE column, Newmark, rigid base, Rayleigh 2% at 1.64/8.2 Hz
import json,numpy as np,sys
P=json.load(open('data/profile.json'))
h=float(sys.argv[1]) if len(sys.argv)>1 else 0.25
z=[];vs=[];rho=[]
for L in P['layers']:
    n=max(1,int(round(L['thickness_m']/h)))
    for i in range(n):
        z.append(L['thickness_m']/n); vs.append(L['vs']); rho.append(L['unit_weight_kn_m3']/9.81)
z=np.array(z);vs=np.array(vs);rho=np.array(rho);ne=len(z);nn=ne+1
G=rho*vs**2
M=np.zeros(nn);K=np.zeros((nn,nn))
for e in range(ne):
    k=G[e]/z[e];m=rho[e]*z[e]/2
    M[e]+=m;M[e+1]+=m
    K[e:e+2,e:e+2]+=k*np.array([[1,-1],[-1,1]])
# free dofs 0..nn-2 (node nn-1 = base)
f=slice(0,nn-1)
Kf=K[f,f];Mf=np.diag(M[f]);r=-K[f,nn-1]  # coupling
import scipy.linalg as sl
w2=sl.eigh(Kf,Mf,eigvals_only=True);fr=np.sqrt(w2[:6])/2/np.pi
print('freqs',fr)
w1,w2_=2*np.pi*1.64,2*np.pi*8.2;xi=0.02
a=2*xi*w1*w2_/(w1+w2_);b=2*xi/(w1+w2_)
C=a*Mf+b*Kf
# relative formulation: Mf u'' + C u' + K u = -Mf*1*ag (rigid base, influence vector 1)
dt=0.005
for comp in 'EN':
    ag=np.loadtxt(f'data/gvda2016_d050m_{comp}_22-47s.txt',comments='#')*9.81
    ag=np.concatenate([ag,np.zeros(1000)])
    beta,gam=0.25,0.5
    Keff=Kf+gam/(beta*dt)*C+Mf/(beta*dt**2)
    lu=sl.lu_factor(Keff)
    n=Kf.shape[0];u=np.zeros(n);v=np.zeros(n);acc=np.zeros(n)
    peak=0;atop=[]
    for i in range(1,len(ag)):
        p=-np.diag(Mf)*ag[i]
        rhs=p+Mf@(u/(beta*dt**2)+v/(beta*dt)+(1/(2*beta)-1)*acc)+C@(gam/(beta*dt)*u+(gam/beta-1)*v+dt*(gam/(2*beta)-1)*acc)
        un=sl.lu_solve(lu,rhs)
        an=(un-u)/(beta*dt**2)-v/(beta*dt)-(1/(2*beta)-1)*acc
        vn=v+dt*((1-gam)*acc+gam*an)
        u,v,acc=un,vn,an
        atop.append(acc[0]+ag[i])
    atop=np.array(atop)
    print(comp,'input PGA g',abs(ag).max()/9.81,'surface PGA g',abs(atop).max()/9.81, 't',np.argmax(abs(atop))*dt+dt)
    np.savetxt(f'output/ref1d_{comp}_h{h}.txt',atop/9.81)
