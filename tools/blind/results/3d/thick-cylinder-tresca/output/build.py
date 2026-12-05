import json, copy, sys
src, dst, h = sys.argv[1], sys.argv[2], float(sys.argv[3])
ps=[float(v) for v in sys.argv[4].split(',')]
m=json.load(open(src))
L=json.load(open("loads.json"))
m["loads"]=L["loads"]; w=L["w"]
m["element_size"]=h
ph0=m["phases"][0]; ph0["loads"]=[[False,0] for _ in w]; ph0["name"]="Initial"
phases=[ph0]
for k,p in enumerate(ps):
    ph=copy.deepcopy(ph0); ph["name"]=f"p={p:g}"; ph["start_from"]=k
    ph["loads"]=[[True, round(p*wi,8)] for wi in w]
    phases.append(ph)
m["phases"]=phases
json.dump(m,open(dst,"w"))
