#!/bin/sh
# Exit with one line as soon as a v2 track needs a decision, or after MINUTES as a heartbeat.
#   scripts/solar_grid_v2/watch.sh MINUTES "LOCAL MASSES" ["HOST:MASSES" ...]
# e.g. scripts/solar_grid_v2/watch.sh 50 "10 12 15 20 25" "USER@HOST-2019:18 22" "USER@HOST-2012:09"
# Intel status is pulled every five minutes into out/solar-grid-v2-dec07/intel/.
cd /Users/greglaughlin/Projects/ember
C=out/solar-grid-v2-dec07
minutes=$1; locals=$2; shift 2
phase() { python3 -c "import json,sys;print(json.load(open(sys.argv[1])).get('phase','?'))" "$1" 2>/dev/null || echo unreadable; }
n=0
while [ $n -lt $minutes ]; do
  for m in $locals; do
    p=$(phase $C/tracks/m$m/status.json)
    case "$p" in running) pgrep -f "track.py $C $(echo $m | sed 's/^0//')\$" >/dev/null || { echo "m$m: status says running but no driver"; exit 0; } ;;
      *) echo "m$m local: $p"; exit 0 ;; esac
  done
  if [ $((n % 5)) -eq 0 ]; then
    for spec in "$@"; do
      host=${spec%%:*}
      scripts/solar_grid_v2/intel.sh pull $host 2>/dev/null || { echo "$host: pull failed"; continue; }
      for m in ${spec#*:}; do
        p=$(phase $C/intel/$host/m$m/status.json)
        [ "$p" = running ] || { echo "m$m on $host: $p"; exit 0; }
      done
    done
  fi
  n=$((n+1)); sleep 60
done
echo "heartbeat after $minutes min: all tracks running"
