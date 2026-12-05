import math,json,sys
a=3.0; zcut=float(sys.argv[1]) if len(sys.argv)>1 else 0.5; n=int(sys.argv[2]) if len(sys.argv)>2 else 40
t0=math.asin(zcut/a)
top=[[0.0,a]]
for i in range(1,n+1):
    t=math.pi/2-(math.pi/2-t0)*i/n
    top.append([round(a*math.cos(t),5),round(a*math.sin(t),5)])
top.append([a,0.0])  # vertical edge x=a from z=zcut to 0
print(json.dumps(top))
