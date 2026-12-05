"""Layered (borehole) Tellus3D model of the drained tunnel, plane flow in a thin slice.
Layers: 0 soil above, 1 tunnel core (very permeable, thickness 2*sqrt(R^2-x^2), 0 outside the tunnel), 2 soil below.
Pipe (permeable) + wall (near-impermeable) box volumes along x=0 from the surface into the core.
Surface pool level +20 m, pipe-top pool level 0 m  -> head difference 20 m.
usage: buildL.py out L D W h w t kp kw nb side"""
import json, math, sys
a=sys.argv; out=a[1]; L,D,W,h,w,t,kp,kw=map(float,a[2:10]); nb=int(a[10]); side=a[11] if len(a)>11 else "fixed"
R=3.0; d=20.0
m=json.load(open('tmp_test.tellus3d'))
mat=lambda name,k,col:{"name":name,"colour":col,"model":"linear_elastic","gamma_unsat":20.0,"gamma_sat":20.0,"e":30000.0,"nu":0.3,"c":1.0,"phi":30.0,"psi":0.0,"k0":None,"hs":None,"ssc":None,"drainage":"drained","k_h":k,"k_v":k,"rayleigh":[0.0,0.0]}
m['materials']=[mat("Soil",1.0,[230,200,120]),mat("Core",kp,[120,120,220]),mat("Wall",kw,[200,100,100])]
m['layers']=[0,1,0]
xs=sorted(set([-L,-R-1.0,R+1.0,L]+[R*math.cos(math.pi*i/nb) for i in range(nb+1)]))
bh=[]
for x in xs:
    s=math.sqrt(max(R*R-x*x,0.0))
    for y in (0.0,W):
        bh.append({"name":f"B{len(bh)}","x":round(x,6),"y":y,"top":0.0,"thicknesses":[round(d-s,6),round(2*s,6),round(D-d-s,6)],"water":None})
m['boreholes']=bh
m['extent']=[-L,0.0,L,W]; m['element_size']=h
hw=w/2
m['volumes']=[{"name":"Wall","min":[-hw-t,0.0,-(d-R)-0.6],"max":[hw+t,W,0.0],"material":2},
              {"name":"Pipe","min":[-hw,0.0,-(d-R)-0.8],"max":[hw,W,0.0],"material":1}]
e=1e-3; xo=L+1 if side=="fixed" else L-e
m['pools']=[{"name":"SurfaceLeft","rect":[-xo,-1.0,-hw-e,W+1]},{"name":"SurfaceRight","rect":[hw+e,-1.0,xo,W+1]},
            {"name":"PipeTop","rect":[-hw,-1.0,hw,W+1]}]
m['initial'].update({"head":0.0,"layers_on":[True]*3,"volumes_on":[True,True],"pools":[[False,0.0]]*3,"seepage":False,"method":"k0"})
ph=m['phases'][0]
ph.update({"name":"Seepage","layers_on":[True]*3,"volumes_on":[True,True],"seepage":True,"pools":[[True,20.0],[True,20.0],[True,0.0]],"head":0.0})
json.dump(m,open(out,'w'),indent=1); print("written",out,len(bh),"boreholes")
