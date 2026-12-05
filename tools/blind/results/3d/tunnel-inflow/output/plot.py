import numpy as np, json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d,r,H=20.0,3.0,20.0; a=np.sqrt(d*d-r*r); A=H/np.log((d+a)/r)
def h_exact(x,z):  # head (datum: tunnel 0, surface 20): sink at z=-a, image source at z=+a
    r1=np.hypot(x,z+a); r2=np.hypot(x,z-a); return H-A*np.log(r2/r1)
# FE heads (L60, h=0.5 m, w=0.2) at nodes
fe=[((0,-30.080),7.6083),((0,-39.901),11.0861),((0,-59.086),12.9184),((5,-20),3.9093),((10,-20),9.0955),((20,-20),13.9144),
    ((3,-10.022),11.7610),((0.964,-10.010),11.5259),((1.5,-1.934),18.5131),((5,-1.956),18.5759),((0,-23.914),1.7537)]
rows=[]
for (x,z),h in fe: rows.append((x,z,h,float(h_exact(x,z))))
for x,z,h,he in rows: print(f"{x:6.2f} {z:8.2f} FE {h:7.3f} exact {he:7.3f} diff {h-he:+.3f}")
json.dump(rows,open('head_check.json','w'))
s=json.load(open('flux_summary.json'))['runs']
fig,ax=plt.subplots(1,3,figsize=(13,3.8))
B=[0.4,0.2,0.1]; Q=[s['L60_h0.25_w0.2'],s['L60_h0.25_w0.1'],s['L60_h0.25_w0.05']]
ax[0].plot(B,Q,'o-',color='#2a6fbb'); ax[0].plot([0,0.4],[48.390,48.390-1.412*0.4],'--',color='gray'); ax[0].set_xlabel('pipe + wall width b [m]'); ax[0].set_ylabel('Q/k [m]'); ax[0].set_title('insert width (L=60 m, h=0.25 m)'); ax[0].set_xlim(-0.02,0.42)
L=[60,90,120,160]; ax[1].plot(L,[s[f'L{l}_h1_w0.2'] for l in L],'o-',color='#2a6fbb'); ax[1].set_xlabel('half-width = depth of model L [m]'); ax[1].set_title('model size (h=1 m)')
hs=[1.0,0.5,0.25]; ax[2].plot(hs,[s['L60_h1_w0.2'],s['L60_h0.5_w0.2'],s['L60_h0.25_w0.2']],'o-',color='#2a6fbb'); ax[2].set_xlabel('element size h [m]'); ax[2].set_title('mesh (L=60 m, b=0.4 m)')
for x in ax: x.grid(alpha=.3)
plt.tight_layout(); plt.savefig('convergence.png',dpi=120)
