#!/bin/bash
# Exit 0 when every geofem_blind box is idle (no lane or task process) and the boxes together hold 54 results.
P=${1:-3d}; O="-o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o LogLevel=ERROR -o ConnectTimeout=15"
n=0; busy=0
while read -r IP SP; do
  r=$(ssh -n $O -p "$SP" "root@$IP" "ls /root/results/$P/*/meta.json 2>/dev/null | wc -l; ps -eo args | grep -cE '^/bin/bash /root/(run_task|lane|one_lane|rerun)[.]sh'") || { busy=1; continue; }
  n=$((n + $(echo "$r" | sed -n 1p))); busy=$((busy + $(echo "$r" | sed -n 2p)))
done < <(vastai show instances --raw | python3 -c "
import json,sys
for i in json.load(sys.stdin):
  if (i.get('label') or '').startswith('geofem_blind') and i.get('ports'): print(i['public_ipaddr'], i['ports']['22/tcp'][0]['HostPort'])")
echo "results $n, busy $busy"; [ "$n" -ge 54 ] && [ "$busy" -eq 0 ]
