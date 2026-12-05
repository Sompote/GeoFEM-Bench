import json,sys
n=10
def ph(name,calc,q,start=None):
    return {"calc":calc,"calculate":True,"drains":[],"dynamic":{"base":"viscous","base_scale":9.81,"base_x":None,"base_y":None,"base_z":None,"bedrock":None,"dt":None,"loads":[],"newmark":[0.25,0.5],"relaxation":[1,1],"time":1,"x_max":"viscous","x_min":"viscous","y_max":"viscous","y_min":"viscous"},
     "from_boreholes":False,"head":-100,"layers_on":[True],"loads":[[q is not None and q!=0, q or 0]]*n,"name":name,"piles_on":[],"plates_on":[True]*n,"pools":[],"seepage":False,"start_from":start,"time":0,"tunnels":[],"volumes_on":[False,True]}
args=sys.argv[1:]
phases=[ph("Plates_on","plastic",0)]
for a in args:
    calc,q=a.split(":"); q=float(q)
    phases.append(ph(("SF" if calc=="safety" else "q")+str(q),calc,q))
print(json.dumps({"phases":phases}))
