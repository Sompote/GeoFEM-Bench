"""Drive a Tellus3D MCP server over stdio: open project, calculate, print surface settlement per phase."""
import json, subprocess, sys, os
proj, nu_u = sys.argv[1], sys.argv[2]
env = dict(os.environ); 
if nu_u != 'default': env['TELLUS3D_NU_U'] = nu_u
p = subprocess.Popen(['/opt/tellus/tellus3d-server'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env, text=True)
i = 0
def rpc(method, params=None, notify=False):
    global i
    msg = {'jsonrpc': '2.0', 'method': method}
    if params is not None: msg['params'] = params
    if not notify: i += 1; msg['id'] = i
    p.stdin.write(json.dumps(msg) + '\n'); p.stdin.flush()
    if notify: return None
    while True:
        r = json.loads(p.stdout.readline())
        if r.get('id') == i: return r
def call(name, args):
    r = rpc('tools/call', {'name': name, 'arguments': args})
    return r['result']['content'][0]['text']
rpc('initialize', {'protocolVersion': '2024-11-05', 'capabilities': {}, 'clientInfo': {'name': 'script', 'version': '1'}})
rpc('notifications/initialized', notify=True)
print(call('open_project', {'path': proj})[:200])
res = json.loads(call('calculate', {'on': 'local'}))
out = {}
for ph in res['phases'][1:]:
    r = json.loads(call('get_results', {'phase': ph['index'], 'quantity': 'uz', 'points': [[0.5, 0.5, 0.0], [0, 0, 0], [0.5,0.5,-10]]}))
    out[ph['name']] = {'max_settlement': ph['max_settlement_m'], 'max_u_exc': ph['max_excess_pore_pressure_kPa'], 'uz': r}
    print(ph['name'], ph['max_settlement_m'], ph['max_excess_pore_pressure_kPa'], json.dumps(r)[:200])
json.dump(out, open(sys.argv[3], 'w'), indent=1)
p.terminate()
