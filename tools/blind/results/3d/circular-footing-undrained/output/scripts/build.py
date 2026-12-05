# Build variants of the Tellus3D project from base_disc.tellus3d
# usage: build.py out.tellus3d variant(smooth|rough) phases...   phases like plastic:-200 safety:-200
import json,sys,subprocess,os
here=os.path.dirname(os.path.abspath(__file__))
base=json.load(open(os.path.join(here,'..','base_disc.tellus3d')))
out,variant=sys.argv[1],sys.argv[2]
a=json.loads(subprocess.check_output(['python3',os.path.join(here,'strips.py')]).decode().splitlines()[0])
b=json.loads(subprocess.check_output(['python3',os.path.join(here,'mkphases.py')]+sys.argv[3:]))
if variant=='rough':
    for p in a['plates']:
        p['interface']={"c":40,"g":3356,"k_n":1e7,"k_s":1e7,"phi":0,"tension":1e6,"thickness":0.01}
base['volumes']=[v for v in base['volumes'] if v['name']!='Footing']
base['initial']['volumes_on']=[True]
for ph in b['phases']: ph['volumes_on']=[True]
base['plates']=a['plates']; base['loads']=a['loads']; base['phases']=b['phases']
if variant=='flex':
    base['plates']=[]
    for ph in base['phases']: ph['plates_on']=[]
json.dump(base,open(out,'w'))
