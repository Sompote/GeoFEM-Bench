#!/bin/bash
# After the current lane of this box ends, run one more lane on all cores with the given tasks.
# Usage: next_lane.sh CORES TASK...
CORES=$1; shift
while ps -eo args | grep -qE "^/bin/bash /root/(run_task|lane)[.]sh"; do sleep 20; done
grep -wE "^($(echo "$@" | tr ' ' '|'))" /root/tasks_all.txt > /root/tasks.txt
echo "$(date -u +%FT%TZ) next lane: $*" >> /root/phase.log
exec /root/lane.sh 3d 1 "$CORES"
