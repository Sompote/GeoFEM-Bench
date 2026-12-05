import json,sys
o=json.load(open(sys.argv[1]))
for c in o[1:]:
  r=c['result']
  if c['call']=='calculate':
    print(r.get('mesh'),r.get('log'))
    for ph in r['phases'][1:]: print('  ',ph['index'],ph['name'],ph['converged'],ph.get('steps'),ph.get('max_displacement_m'),ph.get('plastic_points'),ph.get('message'))
  elif c['call']=='get_results': print(json.dumps(r)[:3000])
  else: print(c['call'],str(r)[:200])
