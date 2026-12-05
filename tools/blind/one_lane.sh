#!/bin/bash
# Wait for the tasks of the multi-lane phase to finish, then continue the queue with one lane on all cores.
while pgrep -f "run_task[.]sh 3d" >/dev/null; do sleep 30; done
echo "$(date -u +%FT%TZ) single lane starts" >> /root/phase.log
exec /root/lane.sh 3d 1 0-63
