import json,numpy as np
r=24**(1/12)
t=3600*r**np.arange(-31,14)   # seconds
tpl={"calc":"consolidation","calculate":True,"drains":[[True,10]],"dynamic":{"base":"viscous","base_scale":9.81,"base_x":None,"base_y":None,"base_z":None,"bedrock":None,"dt":None,"loads":[],"newmark":[0.25,0.5],"relaxation":[1,1],"time":1,"x_max":"viscous","x_min":"viscous","y_max":"viscous","y_min":"viscous"},"from_boreholes":False,"head":3,"layers_on":[],"loads":[],"piles_on":[],"plates_on":[],"pools":[],"seepage":False,"start_from":None,"tunnels":[],"volumes_on":[True]*14}
ph=[dict(tpl,name="Initial_equilibrium",calc="plastic",drains=[[False,0]],time=0)]
prev=0
for i,ti in enumerate(t):
    ph.append(dict(tpl,name=f"C{i+1:02d}",time=float((ti-prev)/86400)))
    prev=ti
json.dump({"phases":ph},open('phases.json','w'))
np.savetxt('times_s.txt',t)
print(len(t),t[:3],t[-3:], np.where(np.isclose(t,3600))[0], np.where(np.isclose(t,86400))[0])
