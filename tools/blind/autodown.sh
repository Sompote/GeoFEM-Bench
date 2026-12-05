#!/bin/bash
# Automatic teardown of the blind-run boxes: every 2 minutes, a geofem_blind box that has been idle on two checks
# in a row (no lane, task, rerun or queued-lane process) has its results, first attempts, interrupted attempts and
# phase log copied to this computer, the copy is verified (every meta.json on the box is present here), and the
# box is destroyed. Exits when no geofem_blind box is left.
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE"
O=(-o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o LogLevel=ERROR -o ConnectTimeout=20)
boxes() { vastai show instances --raw | python3 -c "
import json,sys
for i in json.load(sys.stdin):
  l=i.get('label') or ''
  if l.startswith('geofem_blind'):
    p=(i.get('ports') or {}).get('22/tcp')
    print(l, i['id'], i.get('actual_status'), i.get('public_ipaddr'), p[0]['HostPort'] if p else '-')"; }
while :; do
  LIST=$(boxes); [ -z "$LIST" ] && { echo "$(date -u +%FT%TZ) no boxes left: the blind run is complete"; break; }
  while read -r L ID ST IP SP; do
    [ "$SP" = "-" ] && continue
    busy=$(ssh -n "${O[@]}" -p "$SP" "root@$IP" "ps -eo args | grep -cE '^/bin/bash /root/(run_task|lane|one_lane|next_lane|rerun)[.]sh' || true" 2>/dev/null) || continue
    F="state/idle_$L"
    if [ "$busy" != "0" ]; then echo 0 > "$F"; continue; fi
    n=$(( $(cat "$F" 2>/dev/null || echo 0) + 1 )); echo $n > "$F"; [ "$n" -lt 2 ] && continue
    mkdir -p results results_attempt1 results_interrupted boxes/$L
    ssh -n "${O[@]}" -p "$SP" "root@$IP" "cd /root && mkdir -p results_attempt1 results_interrupted && tar cz results results_attempt1 results_interrupted phase.log 2>/dev/null" > "boxes/$L/final.tgz" || continue
    tar xzf "boxes/$L/final.tgz" -C "$HERE" 2>/dev/null
    ssh -n "${O[@]}" -p "$SP" "root@$IP" "nvidia-smi --query-gpu=name,memory.total --format=csv,noheader; lscpu | grep -E 'Model name|^CPU\(s\)'; free -g | sed -n 2p" > "boxes/$L/hardware.txt" 2>/dev/null
    want=$(ssh -n "${O[@]}" -p "$SP" "root@$IP" "cd /root && ls results/*/*/meta.json results_attempt1/*/*/meta.json 2>/dev/null")
    miss=0; for f in $want; do [ -f "$HERE/$f" ] || miss=$((miss + 1)); done
    if [ "$miss" -ne 0 ]; then echo "$(date -u +%FT%TZ) $L: $miss results missing locally after copy; not destroying"; continue; fi
    vastai destroy instance "$ID" -y >/dev/null 2>&1 && echo "$(date -u +%FT%TZ) $L ($ID) idle, $(echo "$want" | wc -w | tr -d ' ') results saved, destroyed" | tee -a state/box.log
  done <<<"$LIST"
  sleep 60
done
ls results/3d/*/meta.json | wc -l | xargs echo "results on this computer:"
