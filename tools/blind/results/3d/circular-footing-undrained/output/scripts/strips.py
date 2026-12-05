# Equal-area staircase of 10 strips approximating a quarter circle R = 1 m
import math, json
n=10; w=1/n
F=lambda y:0.5*(y*math.sqrt(1-y*y)+math.asin(y))
xs=[round((F((i+1)*w)-F(i*w))/w,4) for i in range(n)]
smooth={"c":0.001,"g":1,"k_n":1e7,"k_s":1,"phi":0,"tension":1e6,"thickness":0.01}
plates=[{"at":0,"axis":"z","d":0.6,"e":3e7,"nu":0.2,"w":0,"lo":[0,round(i*w,4)],"hi":[xs[i],round((i+1)*w,4)],
         "name":f"S{i}","interface":smooth} for i in range(n)]
loads=[{"dir":[0,0,1],"geom":{"kind":"surface","rect":[0,round(i*w,4),xs[i],round((i+1)*w,4)],"z":0},"name":f"q{i}"} for i in range(n)]
A=sum(x*w for x in xs)
print(json.dumps({"plates":plates,"loads":loads}))
print("area",A)
