import numpy as np, json, math
cu=50.; G=5000.; p0=200.; a0=0.05; aeq=0.0508882
# q at elastic points: r, values per phase ; points: x-axis 0.4,0.49375; z-axis r=0.4,0.5; diag r=0.3901(0.28019,0.27125),0.4858
rs=np.array([0.4,0.49375,0.4,0.5,math.hypot(0.2801944,0.27125),math.hypot(0.343375,0.3435417)])
q={400:[1.8928,1.3177,1.0621,0.3211,2.0862,1.2380],450:[3.6595,2.2099,2.8983,1.2924,3.9998,2.1673],
500:[7.4730,4.1709,6.8157,3.3599,8.0897,4.2236],530:[11.587,6.3124,11.0027,5.5690,12.4319,6.4369],
560:[18.1009,9.7485,17.5388,8.9987,19.0426,9.8601],580:[24.0865,12.9653,23.8519,12.3045,25.2847,13.1427],
600:[31.9074,17.2162,32.4770,16.8176,33.8645,17.6973],630:[50.0285,26.4976,51.0328,26.6074,52.1164,27.6510],
660:[79.3548,42.7815,79.9288,41.842,80.5161,43.8435]}
# wall displacement (relative to P2): ux at x-wall, uz roof, uz floor
P2=dict(ux=-0.0000139,uzr=-0.00061679,uzf=-0.00060013)
w={400:(0.0013604,0.00061423,-0.0019255),500:(0.0061512,0.0048163,-0.0064774),560:(0.0151489,0.0125923,-0.0149909),
580:(0.0204238,0.0171572,-0.0199749),600:(0.0275766,0.0233384,-0.0267230),630:(0.0430099,0.0366146,-0.0412888),660:(0.0674442,0.0574392,-0.0643096)}
rows=[]
for p,qq in q.items():
    qq=np.array(qq); m=qq<90
    c=np.mean(rs[m]*(qq[m]/(2*cu))**(1/3))
    cth=aeq*math.exp((p-p0-4*cu/3)/(4*cu))
    ua=None
    if p in w:
        ux,ur,uf=w[p]; ua=(2*(ux-P2['ux'])+(ur-P2['uzr'])+(-(uf-P2['uzf'])))/4
    rows.append((p,c,cth,ua))
    print(f"p={p:5.0f} c_FE={c:.4f} c_theory(aeq)={cth:.4f} ratio={c/cth:.3f}  c/aeq={c/aeq:.3f}", "" if ua is None else f"u_wall={ua*1000:.2f} mm  u_th(ss)={cu*cth**3/(3*G*aeq**2)*1000:.2f} mm")
P=np.array([r[0] for r in rows]); C=np.array([r[1] for r in rows])
B,A=np.polyfit(np.log(C/aeq),P,1)
print("fit p = %.2f + %.2f ln(c/aeq)  (theory 266.67 + 200 ln)"%(A,B))
k=(G/cu)**(1/3)
plim_fit=A+B*math.log(k)
plim_th=p0+4/3*cu*(1+math.log(G/cu))
print("c/a at limit",k,"p_lim from FE fit",plim_fit,"closed form",plim_th)
# displacement-based: small-strain u/a=1/3 <=> (c/a)^3=G/cu
pw=np.array([p for p in w]); uw=np.array([r[3] for r in rows if r[3] is not None])
for aa in (a0,aeq):
  print("p at u_wall/a=1/3 (a=%.4f): %.1f"%(aa,np.interp(aa/3,uw,pw)))
json.dump({"rows":rows,"fit":[A,B],"plim_fit":plim_fit,"plim_th":plim_th},open("analysis.json","w"),indent=1)
