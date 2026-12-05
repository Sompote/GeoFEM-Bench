import json, math, sys
t = math.tan(math.radians(25))
def model(L, endz=8.0, ymax=2.0):
    top = [[0, round(L*t,4)], [L, 0]]
    bas = [[0, round(L*t-4,4)], [L, -4]]
    def rect(x0,x1): return [[x0,0],[x1,0],[x1,ymax],[x0,ymax]]
    def cl(name, mat, x0, x1, bottom, topsec):
        return {"name":name,"material":mat,"plan":rect(x0,x1),"bottom":bottom,
                "top":{"section":{"along":"x","points":topsec}},
                "min":[x0,0,-5],"max":[x1,ymax,L*t]}
    on = {"on":"Bedrock","face":"top","offset":0}
    v = [cl("Bedrock",1,0,L,-5,bas), cl("SoilLayer",0,0,L,on,top)]
    if endz>0:
        v += [cl("EndUp",2,0,endz,on,top), cl("EndDown",2,L-endz,L,on,top)]
    n=len(v)
    return {"extent":[0,0,L,ymax],"volumes":v,
            "initial":{"volumes_on":[True]*n},
            }
L=float(sys.argv[1]); e=float(sys.argv[2]) if len(sys.argv)>2 else 8
print(json.dumps(model(L,e)))
