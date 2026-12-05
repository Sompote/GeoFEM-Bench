import math, json, sys
# quarter model: symmetry planes x=0, y=0; cavity centre (0,0,zc); model x,y in [0,L], z in [-2L,0]
a=0.05; N=int(sys.argv[1]); L=float(sys.argv[2]); cB=float(sys.argv[3]); cA=float(sys.argv[4])
pressures=[float(x) for x in sys.argv[5].split(',')]; out=sys.argv[6]
d=a/N; zc=-L; Ht=2*L
h={}
for i in range(N):
  for j in range(N):
    k=0
    while k<N and ((i+.5)**2+(j+.5)**2+(k+.5)**2)<=N*N: k+=1
    if k>0: h[(i,j)]=k
g=lambda i,j: h.get((i,j),0)
r=lambda v: round(v,10)
RA=0.4; RB=0.15
vols=[{"material":0,"min":[0,0,r(zc-RA)],"max":[RA,RA,r(zc+RA)],"name":"refA","coarseness":cA},
      {"material":0,"min":[0,0,r(zc-RB)],"max":[RB,RB,r(zc+RB)],"name":"refB","coarseness":cB}]
for (i,j),k in sorted(h.items()):
  vols.append({"material":0,"min":[r(i*d),r(j*d),r(zc-k*d)],"max":[r((i+1)*d),r((j+1)*d),r(zc+k*d)],"name":f"cav_{i}_{j}","coarseness":cB})
loads=[{"dir":[0,0,1],"geom":{"kind":"surface","rect":[0,0,L,L],"z":0},"name":"top"},
 {"dir":[1,0,0],"geom":{"at":L,"axis":0,"kind":"side","span":[0,L],"zs":[-Ht,0]},"name":"xmax"},
 {"dir":[0,1,0],"geom":{"at":L,"axis":1,"kind":"side","span":[0,L],"zs":[-Ht,0]},"name":"ymax"}]
for (i,j),k in sorted(h.items()):
  rect=[r(i*d),r(j*d),r((i+1)*d),r((j+1)*d)]
  loads.append({"dir":[0,0,1],"geom":{"kind":"surface","rect":rect,"z":r(zc+k*d)},"name":f"roof_{i}_{j}"})
  loads.append({"dir":[0,0,-1],"geom":{"kind":"surface","rect":rect,"z":r(zc-k*d)},"name":f"floor_{i}_{j}"})
  for ax,(ni,nj) in ((0,(i+1,j)),(1,(i,j+1))):
    kn=g(ni,nj)
    if kn>=k: continue
    at=r((i+1)*d) if ax==0 else r((j+1)*d)
    span=[r(j*d),r((j+1)*dV)] if False else ([r(j*d),r((j+1)*d)] if ax==0 else [r(i*d),r((i+1)*d)])
    dirv=[1,0,0] if ax==0 else [0,1,0]
    if kn==0:
      loads.append({"dir":dirv,"geom":{"at":at,"axis":ax,"kind":"side","span":span,"zs":[r(zc-k*d),r(zc+k*d)]},"name":f"s{ax}_{i}_{j}"})
    else:
      loads.append({"dir":dirv,"geom":{"at":at,"axis":ax,"kind":"side","span":span,"zs":[r(zc+kn*d),r(zc+k*d)]},"name":f"s{ax}u_{i}_{j}"})
      loads.append({"dir":dirv,"geom":{"at":at,"axis":ax,"kind":"side","span":span,"zs":[r(zc-k*d),r(zc-kn*d)]},"name":f"s{ax}l_{i}_{j}"})
nL=len(loads); nV=len(vols); ncav=nV-2
def phase(name,vol_cav,pc,outer):
  Ls=[[True,-outer],[True,-outer],[True,-outer]]+[[pc is not None, pc or 0]]*(nL-3)
  return {"calc":"plastic","calculate":True,"drains":[],"from_boreholes":False,"head":-100,"layers_on":[True],
   "loads":Ls,"name":name,"piles_on":[],"plates_on":[],"pools":[],"seepage":False,"start_from":None,"time":0,"tunnels":[],
   "volumes_on":[True,True]+[vol_cav]*ncav}
ph=[phase("P1_isotropic_200",True,None,200),phase("P2_cavity_open_200",False,200,200)]
for p in pressures: ph.append(phase(f"p_{p:g}",False,p,200))
m={"extent":[0,0,L,L],"boreholes":[{"name":"BH1","thicknesses":[Ht],"top":0,"water":None,"x":L/2,"y":L/2}],
   "volumes":vols,"loads":loads,"phases":ph,"initial":{"from_boreholes":False,"head":-100,"layers_on":[True],"method":"k0","pools":[],"seepage":False,"volumes_on":[True]*nV}}
# check load areas: projected areas should equal octant-staircase projections
ax=[0,0,0]
for l in loads[3:]:
  gm=l["geom"]
  if gm["kind"]=="surface": ax[2]+=(gm["rect"][2]-gm["rect"][0])*(gm["rect"][3]-gm["rect"][1])
  else: ax[gm["axis"]]+=(gm["span"][1]-gm["span"][0])*(gm["zs"][1]-gm["zs"][0])
print("nV",nV,"nL",nL,"proj areas",ax,"quarter-sphere proj xz/yz",math.pi*a*a/2,"xy (both faces)",2*math.pi*a*a/4)
base=json.load(open('base.tellus3d'))
dyn=base['phases'][0]['dynamic']
for p in m['phases']: p['dynamic']=dyn
base.update(m); base['element_size']=float(sys.argv[7]); base['sides']['bottom']='fixed'
json.dump(base,open(out,'w'),indent=1)
