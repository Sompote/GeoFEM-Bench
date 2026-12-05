import math, json, sys
N=32; a=1.0; t=0.1
th=[math.pi/2*i/N for i in range(N+1)]
V=[(a*math.cos(q), a*math.sin(q)) for q in th]   # (x,z)
F=[[0.0,0.0] for _ in V]
for j in range(N):
    (x1,z1),(x2,z2)=V[j],V[j+1]
    L=math.hypot(x2-x1,z2-z1)
    qm=(th[j]+th[j+1])/2; n=(math.cos(qm),math.sin(qm))  # outward from hole into soil
    for k in (j,j+1):
        F[k][0]+=0.5*L*t*n[0]; F[k][1]+=0.5*L*t*n[1]
loads=[]; w=[]
for i,(x,z) in enumerate(V):
    m=math.hypot(*F[i])
    for y in (0.0,t):
        loads.append({"dir":[F[i][0]/m,0,F[i][1]/m],"geom":{"at":[round(x,6),y,round(z,6)],"kind":"point"},"name":f"P{i}_{'f' if y==0 else 'b'}"})
        w.append(m/2)   # force per unit pressure at this node [kN/kPa]
print("total radial force per kPa (should ~ a*t*pi/2*... ):", sum(w))
json.dump({"loads":loads,"w":w},open("loads.json","w"))
