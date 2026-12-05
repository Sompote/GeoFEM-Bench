"""Minimal MCP stdio client for the Tellus3D server: python3 t3d.py calls.json out.json"""
import json, subprocess, sys
calls=json.load(open(sys.argv[1]))
p=subprocess.Popen(["/opt/tellus/tellus3d-server"],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,bufsize=1)
def send(msg):
    p.stdin.write(json.dumps(msg)+"\n"); p.stdin.flush()
def recv(i):
    while True:
        line=p.stdout.readline()
        if not line: raise RuntimeError("server closed")
        try: d=json.loads(line)
        except: continue
        if d.get("id")==i: return d
send({"jsonrpc":"2.0","id":0,"method":"initialize","params":{"protocolVersion":"2024-11-05","capabilities":{},"clientInfo":{"name":"script","version":"1"}}})
info=recv(0)
send({"jsonrpc":"2.0","method":"notifications/initialized"})
out=[{"server":info.get("result",{}).get("serverInfo")}]
for k,(name,args) in enumerate(calls,1):
    send({"jsonrpc":"2.0","id":k,"method":"tools/call","params":{"name":name,"arguments":args}})
    r=recv(k)
    txt="".join(c.get("text","") for c in r.get("result",{}).get("content",[])) if "result" in r else json.dumps(r.get("error"))
    try: txt=json.loads(txt)
    except: pass
    if isinstance(txt,dict): txt.pop("summary",None)
    out.append({"call":name,"args":args,"result":txt})
    print(name, str(txt)[:300], flush=True)
json.dump(out,open(sys.argv[2],"w"),indent=1)
p.terminate()
