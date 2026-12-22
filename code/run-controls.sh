#!/bin/sh
# Builds everything, runs the controls and the small n = 24 runs, and compares with expected/.
# Needs g++ (C++17) and Python 3. The long runs are in run-full.sh.
set -e
cd "$(dirname "$0")"
mkdir -p bin out
for f in *.cpp; do g++ -std=c++17 -O2 -o "bin/${f%.cpp}" "$f"; done
clean() { tr -d '\r' | sed -E 's/ (time|wall|cpu)=[0-9.]+s//g; s/, cpu [0-9.]+ s//; s/  min [0-9]+ cpu [0-9.]+//'; }
B=../bin
cd out
python ../check-elation-theorem.py | clean > elation-theorem.out
# Proposition 4.1 (n = 8: PG(2,8) with an element of order 3 inverting nothing, k = 2)
{ $B/normalizer-a 8 2 "1|2|3,4,5|6,7,8"; $B/normalizer-a 10 8 "1|2|3,4|5,6|7,8|9,10"; } | clean > normalizer-a.out
{ $B/normalizer-b c3 8 2 3 3 sym; $B/normalizer-b c3 10 8 2 2 2 2 sym; $B/normalizer-b c3 24 2 11 11 sym; } | clean > normalizer-b.out
# Proposition 4.2
{ for q in 3 5 7 11 13 17 19 23; do $B/centralizer-23 $q; done; for n in 8 12 16 20 24; do $B/normalizer-b c4r $n; done; } | clean > centralizer-23.out
# Proposition 4.3
{ $B/order5-seeds-a 8 3 3 seeds8.txt; $B/order5-complete 8 3 3 seeds8.txt run 0 99
  $B/order5-seeds-a 19 4 5 seeds19.txt; $B/order5-complete 19 4 5 seeds19.txt run 0 9999
  $B/order5-seeds-a 14 5 3 seeds14.txt; $B/order5-complete 14 5 3 seeds14.txt run 0 99999; } 2>/dev/null | clean > order5.out
$B/order5-seeds-b 2>/dev/null | clean > order5-seeds-24.out
# Proposition 6.1
for n in 8 12 16 20; do $B/starters $n 2>> starters.log | tr -d '\r' > starters$n.txt; done
tr -d '\r' < starters.log > starters.out; rm starters.log
for n in 8 12 16 20; do rm -f ra ras rb rbs
  $B/row-search-a $n run 1 0 ra ras 0 | clean; $B/row-search-b $n starters$n.txt run 1 0 rb rbs 0 2>&1 | clean
  awk '{print $2,$3,$5}' ra > ra1; tr -d '\r' < rb | awk '{print $2,$3,$5}' > rb1
  if cmp -s ra1 rb1; then echo "n=$n: both programs agree on every starter"; else echo "n=$n: DIFFERENT"; fi
done > row-search.out
rm -f ra ras rb rbs ra1 rb1
cd ..
for f in expected/*.out; do
  if cmp -s "$f" "out/$(basename "$f")"; then echo "OK   $(basename "$f")"; else echo "DIFF $(basename "$f")"; fi
done
