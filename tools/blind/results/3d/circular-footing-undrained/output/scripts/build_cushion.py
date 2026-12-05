# Smooth (flexible, shear-free) circular load: uniform pressure applied to the top of a very soft,
# Poisson-free cushion disc (24-sided quarter-circle polygon) so the clay sees uniform normal stress, ~zero shear.
import json,sys,copy
out=sys.argv[1]; size_ref=float(sys.argv[2]); size_disc=float(sys.argv[3]); stages=sys.argv[4:]
p=json.load(open('base_disc.tellus3d'))
mat=copy.deepcopy(p['materials'][1]); mat.update(name='Cushion',model='linear_elastic',e=10.0,nu=0.0)
p['materials'].append(mat)
for v in p['volumes']:
    if v['name']=='Footing': v['material']=2; v['top']=0.1; v['max'][2]=0.1; v['size']=size_disc; v['name']='Cushion'
    if v['name']=='Refine': v['size']=size_ref
p['plates']=[]
p['loads']=[{"dir":[0,0,1],"geom":{"kind":"surface","rect":[0,0,1.0,1.0],"z":0.1},"name":"q"}]
ph0=p['phases'][0]; phs=[]
a=copy.deepcopy(ph0); a['name']='Cushion_on'; a['plates_on']=[]; a['loads']=[[False,0]]; a['volumes_on']=[True,True]; phs.append(a)
for s in stages:
    calc,q=s.split(':'); b=copy.deepcopy(a); b['calc']=calc; b['loads']=[[True,float(q)]]; b['name']=('SF' if calc=='safety' else 'q')+q; phs.append(b)
p['phases']=phs
json.dump(p,open(out,'w'))
