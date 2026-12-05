#!/bin/bash
# One lane of the blind run (on the box, as root): takes the next unclaimed task of the program from
# /root/tasks.txt (longest first) and runs it, until none is left. Usage: lane.sh 2d|3d LANE CORES
PROG=$1; LANE=$2; CORES=$3
mkdir -p /root/claims/$PROG
while read -r ID TO; do
  mkdir /root/claims/$PROG/$ID 2>/dev/null || continue
  /root/run_task.sh "$PROG" "$ID" "$TO" "$CORES" "$LANE"
done < /root/tasks.txt
echo "lane $PROG $LANE done $(date -u +%FT%TZ)"
