import json
g=json.load(open('geom.json'))
lo=g['lo']; up=g['up']; W=g['W']
xs=[p[0] for p in g['plan'] if p[1]==0]
xf=sorted(set([-x for x in xs]+xs))
plan=[[x,0] for x in xf]+[[x,W] for x in reversed(xf)]
lof=sorted([[-x,z] for x,z in lo]+lo); upf=sorted([[-x,z] for x,z in up]+up)
# dedupe x=0
def dd(a):
    o=[];
    for p in a:
        if not o or abs(o[-1][0]-p[0])>1e-9: o.append(p)
    return o
json.dump({"plan":plan,"lo":dd(lof),"up":dd(upf)},open('geom_full.json','w'))
print(len(plan))
