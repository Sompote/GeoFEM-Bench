import json, sys
# 10 strips (triangular push p = s*depth on the wall block face x=0) + 1 constant edge load on the soft base layer end
NS=10; H=5.0; dz=H/NS
loads=[{"dir":[-1,0,0],"geom":{"at":0,"axis":0,"kind":"side","span":[0,0.5],"zs":[-(i+1)*dz,-i*dz]},"name":f"Strip{i+1}"} for i in range(NS)]
loads.append({"dir":[-1,0,0],"geom":{"at":0,"axis":0,"kind":"side","span":[0,0.5],"zs":[-5.2,-5.0]},"name":"BaseEdge"})
PBASE=float(sys.argv[3]) if len(sys.argv)>3 else 45.9
def phase(name,s,start):
    lv=[[True,round(-s*(i+0.5)*dz,4)] for i in range(NS)]+[[True,-PBASE]]
    return {"calc":"plastic","calculate":True,"drains":[],"from_boreholes":False,"head":-20,"layers_on":[True,True],
            "loads":lv,"name":name,"piles_on":[],"plates_on":[],"pools":[],"seepage":False,"start_from":start,"time":0,
            "tunnels":[],"volumes_on":[True,True,True]}
svals=[float(x) for x in sys.argv[1].split(',')]
pvals=[float(x) for x in sys.argv[2].split(',')]
ph=[phase("K0_s9",9.0,None)]
for s in svals: ph.append(phase(f"A_s{s:g}",s,0))
for s in pvals: ph.append(phase(f"P_s{s:g}",s,0))
print(json.dumps({"loads":loads,"phases":ph},separators=(',',':')))
