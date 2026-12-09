#!/bin/sh
# Run v2 tracks on the Intel laptops. From the repo root:
#   scripts/solar_grid_v2/intel.sh deploy HOST          copy solver, driver, tables, grid.json
#   scripts/solar_grid_v2/intel.sh launch HOST MASS     start (or continue) one track, e.g. MASS=18
#   scripts/solar_grid_v2/intel.sh pull HOST            copy status, progress and events back
# HOST is USER@HOST-2019 (2019 laptop) or USER@HOST-2012 (2012 laptop). Both keep the
# campaign under /Users/Shared/ember-v2 with the same relative layout as this repo. The table list
# is out/solar-grid-v2-dec07/intel-files.txt; the solver is the x86_64 cross-build in build-x86_64.
set -e
L=/Users/greglaughlin/Projects/ember
R=/Users/Shared/ember-v2
C=out/solar-grid-v2-dec07
cmd=$1; host=$2
case $cmd in
deploy)
  B=$(python3 -c "import json;print(json.load(open('$C/grid.json'))['binary'].replace('$L/',''))")
  ssh $host "mkdir -p $R/$(dirname $B) $R/$C/source"
  rsync -aL --files-from=$C/intel-files.txt ./ $host:$R/
  rsync -aL $C/source/data $host:$R/$C/source/
  rsync -a $C/build-x86_64/apps/ember-evolve $host:$R/$B
  rsync -a scripts/solar_grid_v2/track.py $host:$R/scripts/solar_grid_v2/
  sed "s#$L#$R#g" $C/grid.json | ssh $host "cat > $R/$C/grid.json"
  grep -v '\.py$' $C/intel-files.txt | ssh $host "cd $R && while read f; do
    if [ \$(wc -c < \"\$f\") -lt 2000000 ] && grep -q -e $L -e /Users/gl396/ember-v2 -e /Users/oklo/ember-v2 \"\$f\"; then
      chmod u+w \"\$f\"; sed -i '' -e 's#$L#$R#g' -e 's#/Users/gl396/ember-v2#$R#g' -e 's#/Users/oklo/ember-v2#$R#g' \"\$f\"; fi; done"
  ;;
launch)
  m=$(printf %02d $3)
  ssh -n $host "cd $R && (nohup caffeinate -i nice -n 5 python3 -B scripts/solar_grid_v2/track.py $C $3 >> $C/m$m-driver.log 2>&1 < /dev/null &)"
  ;;
pull)
  mkdir -p $C/intel/$host
  rsync -a --prune-empty-dirs --include='*/' --include='status.json' --include='progress.csv' --include='events.jsonl' \
    --include='state.json' --exclude='*' $host:$R/$C/tracks/ $C/intel/$host/
  ;;
esac
