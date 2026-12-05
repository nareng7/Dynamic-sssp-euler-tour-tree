#!/bin/bash
# Runs all experiments of the paper (each one 3 times).
#   bash run_all.sh           full run, results in results/
#   bash run_all.sh --quick   short check, results in results_quick/
set -e
cd "$(dirname "$0")"

QUICK=0
[ "$1" == "--quick" ] && QUICK=1
if [ $QUICK -eq 1 ]; then
  OUT=results_quick; RUNS="1"
  RANDOM_SIZES="1000 2000"; GRID_SIDES="32 45"; SYN_UPDATES=200
  ROADS="data/OSM-road-d.Vellore.gr"; ROAD_UPDATES=200
  NY=data/OSM-road-d.Vellore.gr; BIG_UPDATES=1000; BIG_CPS=200,500,1000; DIJ_UPDATES=500; DIJ_CPS=200,500
  Q_UPDATES=200
else
  OUT=results; RUNS="1 2 3"
  RANDOM_SIZES="1000 2000 5000 10000 20000 50000"; GRID_SIDES="32 45 71 100 141 224"; SYN_UPDATES=2000
  ROADS="data/OSM-road-d.Vellore.gr data/OSM-road-d.Chennai.gr data/OSM-road-d.Bengaluru.gr data/USA-road-d.NY.gr"
  ROAD_UPDATES=1000
  NY=data/USA-road-d.NY.gr; BIG_UPDATES=20000; BIG_CPS=1000,5000,10000,20000; DIJ_UPDATES=5000; DIJ_CPS=1000,5000
  Q_UPDATES=1000
fi
mkdir -p $OUT
rm -f $OUT/*.csv $OUT/run.log
log() { echo "[$(date +%H:%M:%S)] $*" | tee -a $OUT/run.log; }

# prevent sleep on macOS
if command -v caffeinate >/dev/null 2>&1; then caffeinate -i -w $$ & fi

# machine details
{
  echo "Date: $(date)"
  if [ "$(uname)" == "Darwin" ]; then
    echo "CPU / chip: $(sysctl -n machdep.cpu.brand_string)"
    echo "Memory (GB): $(( $(sysctl -n hw.memsize) / 1073741824 ))"
    echo "CPU cores: $(sysctl -n hw.ncpu)"
    system_profiler SPHardwareDataType 2>/dev/null | grep -E "Model Name|Model Identifier|Chip|Total Number of Cores|Memory:" || true
    sw_vers
  else
    lscpu | grep -E "Model name|^CPU\(s\)" || true
    free -g | head -2 || true
    uname -a
  fi
  echo "Compiler:"; c++ --version | head -2
  echo "Flags: -std=c++17 -O2 (single-threaded)"
} > $OUT/machine.txt
log "Machine details saved to $OUT/machine.txt"

# build and correctness tests
log "Building ..."
make -s all
log "Running the correctness tests (a few minutes) ..."
if [ $QUICK -eq 1 ]; then
  ./test_loader > $OUT/tests.log 2>&1 && ./test_rr >> $OUT/tests.log 2>&1
else
  make -s test > $OUT/tests.log 2>&1
fi
log "Tests passed."

HDR="label,family,n,m,method,run,queries_per_update,updates_done,update_us,window_update_us,layer1_us,layer2_us,query_us,total_us,affected_k,dijkstra_settled,base_mb,build_mb,mem_mb,peak_mb,build_ms,inserts,deletes_off_tree,deletes_tree,cutoffs,yes_answers,dist_checksum"
for f in e1_synthetic e2_roads e3_updates e4_queries; do echo "$HDR" > $OUT/$f.csv; done

B=./paper_bench
for r in $RUNS; do
  log "=== Run $r ==="
  # E1: synthetic graphs
  for n in $RANDOM_SIZES; do for m in dijkstra rr ett; do
    $B --graph random:$n --method $m --updates $SYN_UPDATES --run $r --label random_$n --out $OUT/e1_synthetic.csv
  done; done
  for s in $GRID_SIDES; do for m in dijkstra rr ett; do
    $B --graph grid:$s --method $m --updates $SYN_UPDATES --run $r --label grid_$((s*s)) --out $OUT/e1_synthetic.csv
  done; done
  log "E1 synthetic graphs done (run $r)"

  # E2: road networks
  for f in $ROADS; do name=$(basename $f .gr); for m in dijkstra rr ett; do
    $B --graph file:$f --method $m --updates $ROAD_UPDATES --run $r --label $name --out $OUT/e2_roads.csv
  done; log "  $name done"; done
  log "E2 road networks done (run $r)"

  # E3: growing number of updates (New York)
  for m in rr ett; do
    $B --graph file:$NY --method $m --updates $BIG_UPDATES --checkpoints $BIG_CPS --run $r --label ny_updates --out $OUT/e3_updates.csv
  done
  $B --graph file:$NY --method dijkstra --updates $DIJ_UPDATES --checkpoints $DIJ_CPS --run $r --label ny_updates --out $OUT/e3_updates.csv
  log "E3 number of updates done (run $r)"

  # E4: connectivity questions (New York)
  for q in 1 10 100; do for m in rr ett; do
    $B --graph file:$NY --method $m --updates $Q_UPDATES --queries $q --run $r --label ny_q$q --out $OUT/e4_queries.csv
  done; done
  log "E4 connectivity questions done (run $r)"
done

rm -f $OUT.zip
if command -v zip >/dev/null 2>&1; then zip -q -r $OUT.zip $OUT; fi
log "ALL DONE. Results are in $OUT/ (and $OUT.zip)."
