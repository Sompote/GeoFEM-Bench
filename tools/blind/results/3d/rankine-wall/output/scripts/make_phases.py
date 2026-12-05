import json, sys
# strip loads: 10 strips of 0.5 m on the wall block's outer face x=0, triangular push p = s*depth
NS=10; H=5.0; dz=H/NS
loads=[{"dir":[-1,0,0],"geom":{"at":0,"axis":0,"kind":"side","span":[0,0.5],"zs":[-(i+1)*dz,-i*dz]},"name":f"Strip{i+1}"} for i in range(NS)]
def phase(name,s,start):
    lv=[[True,-s*(i+0.5)*dz] for i in range(NS)]
    return {"calc":"plastic","calculate":True,"drains":[],"from_boreholes":False,"head":-20,"layers_on":[True,True],
            "loads":lv,"name":name,"piles_on":[],"plates_on":[],"pools":[],"seepage":False,"start_from":start,"time":0,
            "tunnels":[],"volumes_on":[True,True]}
svals=[float(x) for x in sys.argv[1].split(',')]   # active s list
pvals=[float(x) for x in sys.argv[2].split(',')]   # passive s list
ph=[phase("K0_s9",9.0,None)]
for s in svals: ph.append(phase(f"A_s{s:g}",s,0))
for s in pvals: ph.append(phase(f"P_s{s:g}",s,0))
print(json.dumps({"loads":loads,"phases":ph}))
