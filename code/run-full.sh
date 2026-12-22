#!/bin/sh
# The long runs for n = 24, after run-controls.sh. Resumable where noted. JOBS = number of processes (default 6).
set -e
cd "$(dirname "$0")"; mkdir -p full; cd full
J=${JOBS:-6}; B=../bin
# Proposition 4.1, program a (minutes)
$B/normalizer-a 24 2 "1|2|3,4,5,6,7,8,9,10,11,12,13|14,15,16,17,18,19,20,21,22,23,24" > normalizer-a.txt
# Proposition 4.3: 352 seeds, 100 after order5-reduce (use seeds24.txt instead to treat all 352)
$B/order5-seeds-a 24 5 5 seeds24.txt
python ../order5-reduce.py 24 5 5 seeds24.txt reduced24.txt
for i in 0 1 2 3 4; do $B/order5-complete 24 5 5 reduced24.txt run $((i*20)) $((i*20+20)) z5_$i.txt & done; wait
# Second program, for K = 0, ..., 351:
#   python ../order5-cnf.py 24 5 5 seeds24.txt K out.cnf sym ; cadical -q out.cnf      (UNSATISFIABLE each time)
# Proposition 6.1: about 5 + 3 hours of CPU time; restarting the script continues the two searches
$B/starters 24 > starters24.txt
i=0; while [ $i -lt $J ]; do $B/row-search-a 24 run $J $i a_$i.txt as_$i.txt 0 & i=$((i+1)); done; wait
i=0; while [ $i -lt $J ]; do $B/row-search-b 24 starters24.txt run $J $i b_$i.txt bs_$i.txt 0 & i=$((i+1)); done; wait
cat a_*.txt | awk '{print $2,$3,$5}' | sort -n > a.txt
cat b_*.txt | tr -d '\r' | awk '{print $2,$3,$5}' | sort -n > b.txt
cmp a.txt b.txt && awk '{print $2,$3}' a.txt | sort | uniq -c
