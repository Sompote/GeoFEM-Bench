import math,json,sys
# nodes (x,y,uz) from get_results at L=40, sorted per angular sector
data=json.load(open(sys.argv[1]))
import collections
nodes={}
for d in data: nodes[tuple(d['node'][:2])]=d['value']
pts=[(math.hypot(x,y),math.degrees(math.atan2(y,x)),-v*1000) for (x,y),v in nodes.items()]
pts.sort()
for p in pts: print('r=%.4f th=%5.1f uz=%.3f'%p)
# linear fit uz(r) through all nodes with 0.9<r<1.1 (ring average estimator)
sel=[p for p in pts if 0.9<p[0]<1.1]
n=len(sel); mr=sum(p[0] for p in sel)/n; mu=sum(p[2] for p in sel)/n
b=sum((p[0]-mr)*(p[2]-mu) for p in sel)/sum((p[0]-mr)**2 for p in sel)
print('n=%d linear-fit uz(r=1)=%.3f mm slope=%.2f mm/m'%(n,mu+b*(1-mr),b))
