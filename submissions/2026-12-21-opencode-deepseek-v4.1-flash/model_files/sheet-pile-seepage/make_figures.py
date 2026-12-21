import sys, csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from scipy.special import ellipk
sys.path.insert(0, 'output')
import fem_seepage2 as f

T,d,a,L,k,dH = f.T,f.d,f.a,f.L,f.k,f.dH
qex = k*dH*ellipk(np.cos(np.pi*d/(2*T))**2)/(2*ellipk(np.sin(np.pi*d/(2*T))**2))

# Convergence table (P2, geometric grading beta=6)
rows=[]
for nx,ny1,ny4,bx,by in [(40,20,30,6.0,6.0),(80,40,60,6.0,6.0),(120,60,90,6.0,6.0),(160,80,120,6.0,6.0),(200,100,150,6.0,6.0)]:
    r=f.run(nx,ny1,ny4,bx,by,2)
    rows.append((nx,ny1+ny4,r['ntris'],r['ndof'],r['q'],(r['q']/qex-1)*100))
with open('output/convergence.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['nx','ny','ntri','ndof','q_m2_per_s','rel_err_percent'])
    for row in rows: w.writerow(row)

# Flow net / head contour figure from a P1 solve
f.L=40.0
res=f.run(120,60,90,6.0,6.0,1)
mesh=res['mesh']; u=res['u']
# map P1 vertex values to mesh.p ordering via basis doflocs == mesh.p for P1
assert np.allclose(res['basis'].doflocs, mesh.p)
x=mesh.p[0]; y=mesh.p[1]
# Build mirrored full triangulation
pL=mesh.p; tL=mesh.t
pR=np.vstack([-pL[0], pL[1]])
pF=np.hstack([pL,pR]); nL=pL.shape[1]; tR=tL+nL
tF=np.hstack([tL,tR])
hF=np.concatenate([u, 4.0-u])
tri=mtri.Triangulation(pF[0],pF[1],tF.T)
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
cf=ax[0].tricontourf(tri,hF,levels=40,cmap='viridis')
ax[0].tricontour(tri,hF,levels=np.linspace(0,4,17),colors='k',linewidths=0.4)
ax[0].plot([0,0],[4,10],'r-',lw=4,label='sheet pile')
ax[0].plot([-25,25],[0,0],color='k',lw=1.2)
ax[0].plot([-25,25],[10,10],color='k',lw=1.2)
ax[0].set_xlim(-25,25); ax[0].set_ylim(0,10)
ax[0].set_xlabel('x (m)'); ax[0].set_ylabel('y (m, base at 0, ground at 10)')
ax[0].set_title('Total head h (m), full domain (mirrored)')
ax[0].legend(loc='lower right',fontsize=8)
plt.colorbar(cf,ax=ax[0],label='h (m)')

nx_arr=np.array([r[0] for r in rows]); err=np.array([r[5] for r in rows])
ax[1].loglog(np.array([r[3] for r in rows]),err,'o-',label='P2 FEM error vs analytic')
ax[1].axhline(0.01,color='gray',ls='--',lw=0.8,label='0.01 %')
ax[1].set_xlabel('Number of DOFs'); ax[1].set_ylabel('Relative error in q (%)')
ax[1].set_title('Mesh convergence'); ax[1].grid(True,which='both',alpha=0.3); ax[1].legend(fontsize=8)
plt.tight_layout()
plt.savefig('output/seepage_flow_net_and_convergence.png',dpi=160)
print('saved figure; rows:')
for row in rows: print(row)
