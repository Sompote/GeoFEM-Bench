import json,sys
b=json.load(open('base.tellus3d')); m=json.load(open(sys.argv[1]))
dyn=b['phases'][0]['dynamic']
for p in m['phases']: p['dynamic']=dyn
b.update(m); b['element_size']=float(sys.argv[3])
json.dump(b,open(sys.argv[2],'w'),indent=1)
