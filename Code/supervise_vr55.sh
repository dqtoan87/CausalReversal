#!/usr/bin/env bash
# Supervisor for vr55: starts missing lanes when the GPU has room, restarts lanes that died, then summarizes.
# Resumable and safe to rerun (each lane skips the replicates already stored).
# Run from Code/:  setsid nohup bash supervise_vr55.sh > ../Result/logs/vr55_supervisor.log 2>&1 < /dev/null &
# Stop:  touch ../Result/vr55/STOP      Status:  bash supervise_vr55.sh status
set -uo pipefail
cd "$(dirname "$0")"
L=../Result/logs; OUT=../Result/vr55; MAXLANES=${MAXLANES:-6}; MINFREE=${MINFREE:-1800}
mkdir -p $OUT $L
lanes() {   # order = start priority; the bridge check uses the first 50 of the 200 vr22 replicates per family
  echo "matched x 0 0"
  echo "table2 tabular -3 0"
  # the tabular bridge lane is slow; it runs as two lanes over the same first 50 replicates (stored replicates are kept)
  echo "bridge image 0 50"; echo "bridge tabular 0 25"; echo "bridge tabular 25 50"
  # replicates 38-49 of the tabular bridge were also run as a separate process (bridge_tabular_38_50.json) and merged into
  # bridge_tabular_25_50.json; the summary merges all bridge files by replicate index, and each replicate depends only on its index
  # Table 2 image check of the σ̂ variants: reduced on 2026-12-13 from 1,000 to the first 250 replicates (GPU shared);
  # replicates already stored by the stopped lanes 250-500 and 750-1000 stay in their files and enter the summary.
  echo "table2 image -3 250"
}
count() {  # part family start end -> number of stored replicates
  python3 -c "
import json,os
part,fam,s,e='$1','$2',int('$3'),int('$4')
if part=='matched':
    p='$OUT/matched.json'; n=len(json.load(open(p))['reps']) if os.path.exists(p) else 0; print(n, 40)
else:
    p='$OUT/%s_%s_%d_%d.json'%(part,fam,s,e); n=len(json.load(open(p))['reps']) if os.path.exists(p) else 0; print(n, e-s)
" 2>/dev/null || echo "0 1"
}
pat() { if [ "$1" = matched ]; then echo "vr55_checks.py matched"; else echo "vr55_checks.py $1 --family $2 --start $3 --end $4"; fi; }
if [ "${1:-}" = status ]; then
  while read p f s e; do read n t < <(count $p $f $s $e); r=$(pgrep -f "$(pat $p $f $s $e)" > /dev/null && echo running || echo idle)
    echo "$p $f $s-$e: $n of $t ($r)"; done < <(lanes)
  nvidia-smi --query-gpu=memory.free,utilization.gpu --format=csv,noheader; exit 0
fi
while true; do
  [ -f $OUT/STOP ] && { echo "stop requested $(date)"; exit 0; }
  todo=0; running=$(pgrep -fc "vr55_checks.py (table2|bridge|matched)")
  free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)
  while read p f s e; do
    read n t < <(count $p $f $s $e)
    [ "$n" -ge "$t" ] && continue
    todo=$((todo + 1))
    pgrep -f "$(pat $p $f $s $e)" > /dev/null && continue
    if [ "$running" -lt "$MAXLANES" ] && [ "$free" -gt "$MINFREE" ]; then
      if [ "$p" = matched ]; then python3 vr55_checks.py matched >> $L/vr55_matched.log 2>&1 &
      else python3 vr55_checks.py $p --family $f --start $s --end $e >> $L/vr55_${p}_${f}_${s}.log 2>&1 & fi
      echo "$(date) started $p $f $s-$e (free ${free} MiB)"; running=$((running + 1)); sleep 90
      free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)
    fi
  done < <(lanes)
  if [ "$todo" -eq 0 ]; then
    python3 vr55_checks.py summarize > $L/vr55_summarize.log 2>&1 && echo "VR55 DONE $(date)" || echo "VR55 SUMMARIZE FAILED $(date)"
    exit 0
  fi
  sleep 300
done
