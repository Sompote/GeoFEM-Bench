import json, subprocess, os
class Tellus:
    def __init__(self):
        env=dict(os.environ); env["LD_LIBRARY_PATH"]=open("/opt/tellus/ld_library_path").read().strip()
        self.p=subprocess.Popen(["/opt/tellus/tellus3d-server"],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,env=env)
        self.i=0
        self.req("initialize",{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"script","version":"1"}})
        self.p.stdin.write(json.dumps({"jsonrpc":"2.0","method":"notifications/initialized"})+"\n"); self.p.stdin.flush()
    def req(self,m,params):
        self.i+=1
        self.p.stdin.write(json.dumps({"jsonrpc":"2.0","id":self.i,"method":m,"params":params})+"\n"); self.p.stdin.flush()
        while True:
            r=json.loads(self.p.stdout.readline())
            if r.get("id")==self.i: return r
    def call(self,name,**args):
        r=self.req("tools/call",{"name":name,"arguments":args})
        c=r["result"]
        if c.get("structuredContent"): return c["structuredContent"]
        t=c["content"][0]["text"]
        try: return json.loads(t)
        except: return t
