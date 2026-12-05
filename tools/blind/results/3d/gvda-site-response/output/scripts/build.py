import json,math,sys
P=json.load(open('data/profile.json'))
h=float(sys.argv[1]); W=float(sys.argv[2]); out=sys.argv[3]
nu=0.3
w1,w2=2*math.pi*1.64,2*math.pi*8.2;xi=0.02
a=2*xi*w1*w2/(w1+w2);b=2*xi/(w1+w2)
mats=[]
for i,L in enumerate(P['layers']):
    g=L['unit_weight_kn_m3'];G=g/9.81*L['vs']**2;E=2*G*(1+nu)
    mats.append({"c":1,"colour":[200,180-(i*2)%120,120+(i*2)%120],"drainage":"drained","e":E,"gamma_sat":g,"gamma_unsat":g,
      "hs":None,"k0":None,"k_h":1,"k_v":1,"model":"linear_elastic","name":L['name'],"nu":nu,"phi":30,"psi":0,"rayleigh":[a,b],"ssc":None})
n=len(mats)
dyn={"base":"none","base_scale":9.81,"base_x":None,"base_y":None,"base_z":None,"bedrock":None,"dt":0.005,"loads":[],"newmark":[0.25,0.5],"relaxation":[1,1],"time":30.0,"x_max":"tied","x_min":"tied","y_max":"tied","y_min":"tied"}
m={"boreholes":[{"name":"BH","thicknesses":[L['thickness_m'] for L in P['layers']],"top":0,"water":None,"x":W/2,"y":W/2}],
 "drains":[],"element_size":h,"extent":[0,0,W,W],"format":"tellus3d-project","free_water":None,
 "initial":{"from_boreholes":False,"head":-60,"layers_on":[True]*n,"method":"k0","pools":[],"seepage":False,"volumes_on":[]},
 "layers":list(range(n)),"loads":[],"materials":mats,"monitors":[[W/2,W/2,0],[W/2,W/2,-50]],"open_sides":[False]*5,
 "phases":[{"calc":"plastic","calculate":True,"drains":[],"dynamic":dict(dyn),"from_boreholes":False,"head":-60,"layers_on":[True]*n,"loads":[],"name":"Phase_1","piles_on":[],"plates_on":[],"pools":[],"seepage":False,"start_from":None,"time":0,"tunnels":[],"volumes_on":[]}],
 "piles":[],"plates":[],"pools":[],"pore_profile":[],"refine":[],"sides":{"bottom":"fixed","x_max":"normal","x_min":"normal","y_max":"normal","y_min":"normal"},
 "signals":[],"tunnels":[],"version":1,"volumes":[]}
json.dump(m,open(out,'w'),indent=1)
print(a,b)
