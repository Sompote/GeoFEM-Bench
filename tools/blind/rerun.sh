#!/bin/bash
# Second attempt of a task that failed for a run-condition reason (out-of-memory crashes with three lanes):
# keeps the first attempt in /root/results_attempt1, waits until the queue is finished, then reruns the task
# alone on all cores with an extended time limit. Usage: rerun.sh PROG TASK TIMEOUT_SEC REASON
PROG=$1; ID=$2; TO=$3; REASON=$4
mkdir -p /root/results_attempt1/$PROG
[ -d /root/results/$PROG/$ID ] && mv /root/results/$PROG/$ID /root/results_attempt1/$PROG/
echo "$(date -u +%FT%TZ) $ID: first attempt moved to results_attempt1; rerun queued (timeout $TO s): $REASON" >> /root/phase.log
sleep 60
while ps -eo args | grep -qE "^/bin/bash /root/(run_task|lane|one_lane)[.]sh"; do sleep 30; done
echo "$(date -u +%FT%TZ) $ID: rerun starts" >> /root/phase.log
/root/run_task.sh "$PROG" "$ID" "$TO" 0-63 1
printf 'second attempt, time limit %s s (task.toml: 3600 s); reason: %s\nfirst attempt: /root/results_attempt1/%s/%s\n' "$TO" "$REASON" "$PROG" "$ID" > /root/results/$PROG/$ID/RERUN.txt
echo "$(date -u +%FT%TZ) $ID: rerun finished" >> /root/phase.log
