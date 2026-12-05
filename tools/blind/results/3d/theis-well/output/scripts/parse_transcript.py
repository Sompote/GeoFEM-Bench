"""Parse Tellus3D get_results outputs from a Claude session transcript (jsonl) into a JSON file:
{quantity: {phase_name: [[x,y,z,value],...]}}  (node coordinates, deduplicated)"""
import json,sys
src,dst=sys.argv[1],sys.argv[2]
out={}
for line in open(src):
    try: rec=json.loads(line)
    except: continue
    msg=rec.get('message',{})
    cont=msg.get('content')
    if not isinstance(cont,list): continue
    for c in cont:
        if c.get('type')!='tool_result': continue
        cc=c.get('content')
        texts=[]
        if isinstance(cc,str): texts=[cc]
        elif isinstance(cc,list): texts=[x.get('text','') for x in cc if isinstance(x,dict)]
        for t in texts:
            i=t.find('{')
            if i<0: continue
            try: d=json.loads(t[i:t.rfind('}')+1])
            except: continue
            if 'values' not in d or 'phase_name' not in d: continue
            q=d['quantity']; ph=d['phase_name']
            nodes={}
            for v in d['values']:
                nodes[tuple(v['node'])]=v['value']
            out.setdefault(q,{})[ph]=[list(k)+[val] for k,val in sorted(nodes.items())]
json.dump(out,open(dst,'w'))
for q in out: print(q,len(out[q]),sorted(out[q])[:3])
