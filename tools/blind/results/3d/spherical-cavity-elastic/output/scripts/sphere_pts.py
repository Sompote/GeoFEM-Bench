import json, math, sys
def make(R, nphi=12, nth=12):
    plan=[[0,0]]+[[round(R*math.cos(math.pi/2*i/nth),5),round(R*math.sin(math.pi/2*i/nth),5)] for i in range(nth+1)]
    pts=[[0,0,R]]
    for j in range(1,nphi+1):
        phi=math.pi/2*j/nphi; r=R*math.sin(phi); z=R*math.cos(phi)
        for i in range(nth+1):
            th=math.pi/2*i/nth
            pts.append([round(r*math.cos(th),5),round(r*math.sin(th),5),round(max(z,0),5)])
    return plan,pts
R=float(sys.argv[1]); n=int(sys.argv[2])
plan,pts=make(R,n,n)
print(json.dumps({"plan":plan,"top":{"points":pts}}))
