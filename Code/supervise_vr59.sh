#!/usr/bin/env bash
# Supervisor for vr59 (image-feature bounds without σ̂): starts lanes when the GPU has room, restarts lanes that died.
# Resumable: every lane skips the replicates already stored, so it is safe to rerun after a reboot.
# Run from Code/:  setsid nohup bash supervise_vr59.sh > ../Result/logs/vr59_supervisor.log 2>&1 < /dev/null &
# Stop:  touch ../Result/vr59/STOP      Status:  bash supervise_vr59.sh status
set -uo pipefail
cd "$(dirname "$0")"
export VR59_CACHE=${VR59_CACHE:-$(pwd)/../Result/vr59/cache} NUMPY_MADVISE_HUGEPAGE=0 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
L=../Result/logs; OUT=../Result/vr59; MAXLANES=${MAXLANES:-4}; MINFREE=${MINFREE:-3000}
mkdir -p $OUT $L
LANES="-3:0 0:200 200:400 400:600 600:800 800:1000"
count() { python3 -c "
import json,os
p='$OUT/image_$1_$2.json'; print(len(json.load(open(p))['reps']) if os.path.exists(p) else 0)" 2>/dev/null || echo 0; }
pat() { echo "vr59_image_bounds.py boot --start $1 --end $2\$"; }
if [ "${1:-}" = status ]; then
  for x in $LANES; do s=${x%%:*}; e=${x##*:}; r=$(pgrep -f "$(pat $s $e)" > /dev/null && echo running || echo idle); echo "$s..$e: $(count $s $e) of $((e - s)) ($r)"; done
  nvidia-smi --query-gpu=memory.free,utilization.gpu --format=csv,noheader; exit 0
fi
echo "$(date) supervisor pid $$ cache $VR59_CACHE"
[ -f "$VR59_CACHE/Z64.npy" ] && [ -f "$VR59_CACHE/X_image.npy" ] || python3 vr59_image_bounds.py prep >> $L/vr59_prep.log 2>&1
while true; do
  [ -f $OUT/STOP ] && { echo "stop requested $(date)"; exit 0; }
  todo=0
  for x in $LANES; do
    s=${x%%:*}; e=${x##*:}
    [ "$(count $s $e)" -ge $((e - s)) ] && continue
    todo=$((todo + 1))
    pgrep -f "$(pat $s $e)" > /dev/null && continue
    running=$(pgrep -fc "vr59_image_bounds.py boot")
    free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)
    if [ "$running" -lt "$MAXLANES" ] && [ "$free" -gt "$MINFREE" ]; then
      nohup python3 vr59_image_bounds.py boot --start $s --end $e >> $L/vr59_image_$s.log 2>&1 &
      echo "$(date) started $s..$e pid $! (free ${free} MiB)"; sleep 45
    fi
  done
  [ "$todo" -eq 0 ] && { echo "VR59 BOOT DONE $(date)"; exit 0; }
  sleep 60
done
