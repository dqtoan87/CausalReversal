#!/usr/bin/env bash
# Supervisor for vr61 (lesions of at least 2.5 mm): starts lanes when the GPU has room, restarts lanes that died.
# Resumable: every lane skips the replicates already stored, so it is safe to rerun after a reboot.
# Run from Code/:  setsid nohup bash supervise_vr61.sh > ../Result/logs/vr61_supervisor.log 2>&1 < /dev/null &
# Stop:  touch ../Result/vr61/STOP      Status:  bash supervise_vr61.sh status
set -uo pipefail
cd "$(dirname "$0")"
export NUMPY_MADVISE_HUGEPAGE=0 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
L=../Result/logs; OUT=../Result/vr61; MAXLANES=${MAXLANES:-5}
mkdir -p $OUT $L
LANES="image:-3:0 tabular:-3:0 image:0:500 tabular:0:250 tabular:250:500 tabular:500:750 tabular:750:1000 image:500:1000"
count() { python3 -c "
import json,os
p='$OUT/$1_$2_$3.json'; print(len(json.load(open(p))['reps']) if os.path.exists(p) else 0)" 2>/dev/null || echo 0; }
pat() { echo "vr61_export_rule.py boot --family $1 --start $2 --end $3\$"; }
if [ "${1:-}" = status ]; then
  for x in $LANES; do IFS=: read -r f s e <<< "$x"; r=$(pgrep -f "$(pat $f $s $e)" > /dev/null && echo running || echo idle); echo "$f $s..$e: $(count $f $s $e) of $((e - s)) ($r)"; done
  nvidia-smi --query-gpu=memory.free,utilization.gpu --format=csv,noheader; exit 0
fi
echo "$(date) supervisor pid $$"
while true; do
  [ -f $OUT/STOP ] && { echo "stop requested $(date)"; exit 0; }
  todo=0
  for x in $LANES; do
    IFS=: read -r f s e <<< "$x"
    [ "$(count $f $s $e)" -ge $((e - s)) ] && continue
    todo=$((todo + 1))
    pgrep -f "$(pat $f $s $e)" > /dev/null && continue
    running=$(pgrep -fc "vr61_export_rule.py boot"); need=$([ "$f" = image ] && echo 6000 || echo 2500)
    free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)
    if [ "$running" -lt "$MAXLANES" ] && [ "$free" -gt "$need" ]; then
      nohup python3 vr61_export_rule.py boot --family $f --start $s --end $e >> $L/vr61_${f}_$s.log 2>&1 &
      echo "$(date) started $f $s..$e pid $! (free ${free} MiB)"; sleep 40
    fi
  done
  [ "$todo" -eq 0 ] && { echo "VR61 BOOT DONE $(date)"; exit 0; }
  sleep 60
done
