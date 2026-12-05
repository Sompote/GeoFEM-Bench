"""Inflow from the Tellus3D runs.
Q per metre = k_pipe * w * dh/dz in the permeable pipe (1-D flow, exact by continuity: all inflow leaves through it),
then scaled to an exact 20 m head difference: Q20 = Q * 20 / (20 - h_tunnel) (linear problem),
where h_tunnel is the computed head in the tunnel core (pipe top held at 0, ground surface at +20).
k_soil = 1 in the model -> results are Q/k; multiply by k = 1e-6 m/s."""
import numpy as np, json
kp=1e5
runs={ # name: (L, h, w, t, [z_top,h_top], [z_bot,h_bot], h_tunnel)
 'L60_h1_w0.2':   (60, 1.0, 0.2, 0.1,  (-0.944444,0.0022669148), (-16.055556,0.0385367678), 0.0426371588),
 'L90_h1_w0.2':   (90, 1.0, 0.2, 0.1,  (-0.944444,0.0022773001), (-16.055556,0.0387133230), 0.0428329164),
 'L120_h1_w0.2':  (120,1.0, 0.2, 0.1,  (-0.944444,0.0022791386), (-16.055556,0.0387445791), 0.0428675794),
 'L160_h1_w0.2':  (160,1.0, 0.2, 0.1,  (-0.944444,0.0022797739), (-16.055556,0.0387553794), 0.0428795611),
 'L60_h0.5_w0.2': (60, 0.5, 0.2, 0.1,  (-1.888889,0.0045133283), (-13.930556,0.0332844801), 0.0424643453),
 'L120_h0.5_w0.2':(120,0.5, 0.2, 0.1,  (-0.944444,0.0022683946), (-16.055556,0.0385609057), 0.0426853525),
 'L60_h0.25_w0.2':(60, 0.25,0.2, 0.1,  (-0.957746,0.0022854884), (-16.042254,0.0382800842), 0.0424274788),
 'L60_h0.25_w0.1':(60, 0.25,0.1, 0.05, (-0.957746,0.0045884780), (-16.042254,0.0768496387), 0.0847508624),
 'L60_h0.25_w0.05':(60,0.25,0.05,0.025,(-0.957746,0.0091658716), (-16.042254,0.1534989317), 0.1688329515),
}
res={}
print(f"{'run':18s} {'Q/k raw':>9s} {'h_tun':>7s} {'Q/k (dH=20)':>11s}")
for n,(L,h,w,t,a,b,ht) in runs.items():
    q=kp*w*(b[1]-a[1])/(a[0]-b[0]); q20=q*20/(20-ht); res[n]=q20
    print(f"{n:18s} {q:9.3f} {ht:7.4f} {q20:11.3f}")
# width (pipe+2*wall) extrapolation to zero at L60 h0.25
B=np.array([0.4,0.2,0.1]); Qb=np.array([res['L60_h0.25_w0.2'],res['L60_h0.25_w0.1'],res['L60_h0.25_w0.05']])
p=np.polyfit(B,Qb,1); q0=p[1]; pq=np.polyfit(B,Qb,2)
print('width: linear fit Q(b)=%.3f + %.3f b  -> Q(b=0)=%.3f ; quadratic -> %.3f'%(p[1],p[0],p[1],pq[2]))
# domain factor (h=1 series) relative to L60
dom={L:res[f'L{L}_h1_w0.2'] for L in (60,90,120,160)}
Qinf=dom[160]+(dom[160]-dom[120])*0.5   # small tail (differences shrink rapidly)
fd=Qinf/dom[60]
print('domain series',dom,' Q(L->inf)~%.3f  factor %.4f'%(Qinf,fd))
print('domain check h=0.5: L120/L60 = %.4f'%(res['L120_h0.5_w0.2']/res['L60_h0.5_w0.2']))
# mesh: h 0.5 -> 0.25 at L60 w0.2; Richardson (p=2)
q05,q025=res['L60_h0.5_w0.2'],res['L60_h0.25_w0.2']; qh0=q025+(q025-q05)/3; fm=qh0/q025
print('mesh: h0.5 %.3f h0.25 %.3f -> h->0 %.3f (factor %.4f)'%(q05,q025,qh0,fm))
Qfin=q0*fd*fm
k=1e-6
print('FINAL Q/k = %.3f  -> Q = %.4e m3/s/m'%(Qfin,Qfin*k))
print('without width extrapolation (finest insert b=0.1): %.4e'%(res['L60_h0.25_w0.05']*fd*fm*k))
json.dump({'Q_over_k':Qfin,'Q':Qfin*k,'runs':res,'width_fit':list(p),'domain_factor':fd,'mesh_factor':fm},open('flux_summary.json','w'),indent=1)
