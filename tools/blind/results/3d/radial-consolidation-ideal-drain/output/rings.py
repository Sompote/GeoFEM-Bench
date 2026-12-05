import math,json
def arc(r,n): return [[round(r*math.cos(math.pi/2*i/n),6),round(r*math.sin(math.pi/2*i/n),6)] for i in range(n+1)]
N=6
radii=[0.025,0.03,0.037,0.047,0.06,0.08,0.11,0.15,0.2,0.28,0.38,0.5]
rings=[]
for a,b in zip(radii[:-1],radii[1:]):
    poly=arc(b,N)+arc(a,N)[::-1]
    rings.append((f"R{a:.3f}_{b:.3f}",poly))
print(json.dumps({"hole":[[0,0]]+arc(0.025,N)}))
for n,p in rings: print(n,json.dumps(p))
