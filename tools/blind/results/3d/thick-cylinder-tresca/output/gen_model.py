"""Build Tellus3D project: half annulus (x>=0) in x-z section, plane-strain slice in y.
usage: gen_model.py base.tellus3d out.tellus3d N t h p1,p2,..."""
import json, copy, sys, math
src,dst=sys.argv[1],sys.argv[2]; N=int(sys.argv[3]); t=float(sys.argv[4]); h=float(sys.argv[5])
ps=[float(v) for v in sys.argv[6].split(',')]
a,b=1.0,2.0
m=json.load(open(src))
mat=m["materials"][1]; mat.update(model="mohr_coulomb",e=15000.0,nu=0.49,c=50.0,phi=0.0,psi=0.0,gamma_unsat=0.0,gamma_sat=0.0)
m["extent"]=[0.0,0.0,2.0,t]
def arc(r,n,th0,th1): return [[round(r*math.cos(th0+(th1-th0)*i/n),7),round(r*math.sin(th0+(th1-th0)*i/n),7)] for i in range(n+1)]
# upper quarter: x from 0..2 ; inner arc from theta=90 -> 0
inU=arc(a,N,math.pi/2,0); outU=arc(b,N,math.pi/2,0)
inL=arc(a,N,-math.pi/2,0); outL=arc(b,N,-math.pi/2,0)
vol0=m["volumes"][0]
def mk(name,bot,top):
    v=copy.deepcopy(vol0); v["name"]=name
    v["bottom"]={"section":{"along":"x","points":bot}}; v["top"]={"section":{"along":"x","points":top}}
    v["plan"]=[[0,0],[2,0],[2,t],[0,t]]
    zs=[p[1] for p in bot+top]; v["min"]=[0,0,min(zs)]; v["max"]=[2,t,max(zs)]
    return v
U=mk("Upper", inU+[[2.0,0.0]], outU)
L=mk("Lower", outL, inL+[[2.0,0.0]])
RI=float(__import__('os').environ.get('RING_RI','0.9')); ER=float(__import__('os').environ.get('RING_E','200'))
ring=copy.deepcopy(mat); ring.update(name="Ring",model="linear_elastic",e=ER,nu=0.0,c=1000.0,colour=[200,80,80])
m["materials"]=m["materials"][:2]+[ring]
inRU=arc(RI,N,math.pi/2,0); inRL=arc(RI,N,-math.pi/2,0)
RU=mk("RingUpper", inRU+[[a,0.0]], inU[:-1]+[[a,0.0]]); RU["material"]=2
RL=mk("RingLower", inL[:-1]+[[a,0.0]], inRL+[[a,0.0]]); RL["material"]=2
RO=b+(a-RI)
outRU=arc(RO,N,math.pi/2,0); outRL=arc(RO,N,-math.pi/2,0)
OU=mk("OuterRingUpper", outU+[[RO,0.0]], outRU); OU["material"]=2
OL=mk("OuterRingLower", outRL, outL+[[RO,0.0]]); OL["material"]=2
for v in (U,L,RU,RL,OU,OL): v["plan"]=[[0,0],[RO,0],[RO,t],[0,t]]; v["max"][0]=RO
m["extent"]=[0.0,0.0,RO,t]
m["volumes"]=[U,L,RU,RL,OU,OL]
m["sides"]={"bottom":"fixed","x_max":"free","x_min":"normal","y_min":"normal","y_max":"normal"}
m["element_size"]=h
S0=float(sys.argv[7]) if len(sys.argv)>7 else 200.0
# nodal loads (lumped from uniform pressure on the polygon facets), theta from -90 to 90
th=[-math.pi/2+math.pi*i/(2*N) for i in range(2*N+1)]
loads=[]; w=[]; side=[]
for r,sgn,tag in ((RI,1.0,'I'),(RO,-1.0,'O'))[:(2 if S0>0 else 1)]:
    V=[(r*math.cos(q),r*math.sin(q)) for q in th]
    F=[[0.0,0.0] for _ in V]
    for j in range(2*N):
        (x1,z1),(x2,z2)=V[j],V[j+1]; Ls=math.hypot(x2-x1,z2-z1); qm=(th[j]+th[j+1])/2
        for k in (j,j+1):
            F[k][0]+=sgn*0.5*Ls*t*math.cos(qm); F[k][1]+=sgn*0.5*Ls*t*math.sin(qm)
    for i,(x,z) in enumerate(V):
        mg=math.hypot(*F[i])
        for y in (0.0,t):
            loads.append({"dir":[F[i][0]/mg,0,F[i][1]/mg],"geom":{"at":[round(x,7),y,round(z,7)],"kind":"point"},"name":f"{tag}{i}{'f' if y==0 else 'b'}"})
            w.append(mg/2*(a/RI if tag=='I' else b/RO)); side.append(tag)
m["loads"]=loads
m["initial"]["head"]=-50.0
ph0=copy.deepcopy(m["phases"][0]); ph0["loads"]=[[False,0] for _ in w]; ph0["name"]="Initial"; ph0["volumes_on"]=[True]*6
m["initial"]["volumes_on"]=[True]*6
ph0["head"]=-50.0
phases=[ph0]
ps=[0.0]+ps
for k,p in enumerate(ps):
    ph=copy.deepcopy(ph0); ph["name"]=f"p={p:g}"; ph["start_from"]=k
    ph["loads"]=[[True,round(((p+S0) if sd=='I' else S0)*wi,9)] for wi,sd in zip(w,side)]
    if p==0:
        if S0==0: continue
        ph["name"]=f"prestress {S0:g}"
    ph["start_from"]=len(phases)-1
    phases.append(ph)
m["phases"]=phases
json.dump(m,open(dst,"w"))
print("loads",len(loads),"sum force/kPa",sum(w))
