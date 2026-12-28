#!/bin/zsh
# Same-harness timing of every solver, clang and all-GCC builds -> results/timing_same_<tag>.csv,
# plus sensitivities (g-lam vs ivLam2) and multi-thread throughput -> results/timing_extra_<tag>.txt.
# COMPILERS="gcc" limits it to one build, NO_EXTRA=1 skips the second file.
# Waits until the 1-minute load average is below 4 before each block. Several hours.
# Scenario sets are timed on contiguous 100k-record slices (natural, sequential order of the grid)
# and on shuffled copies of the same slices.
G="${0:A:h:h}"; cd "$G"; T=${1:-m2}; R=${R:-results}; out=$R/timing_same_$T.csv; extra=$R/timing_extra_$T.txt
D=data/scenarios; PY=${PY:-python3}
# quiet: wait (at most 20 min, then go on and log it) for the 1-minute load average to drop below 4.
# Every timed call is limited to LIMIT seconds; limit hits go to results/chain_events.log.
ev=results/chain_events.log; LIMIT=${LIMIT:-2400}
# side jobs started by hand during a chain run carry "glam_extra_job" in their command line; timing
# must not overlap them, so wait for them first (logged)
pgrep -f glam_extra_job >/dev/null && echo "WAIT $(date +%H:%M) timing: waiting for side job" >> $ev
while pgrep -f glam_extra_job >/dev/null; do sleep 60; done
quiet() { local w=0; while (( $(sysctl -n vm.loadavg | awk '{print int($2)}') >= 4 )); do
  sleep 30; (( ++w >= 40 )) && { echo "BUSY $(date +%H:%M) timing: load still >= 4 after 20 min, continuing" >> $ev; break; }; done; }
lim() { timeout $LIMIT "$@"; local r=$?; (( r == 124 )) && echo "TIMEOUT $(date +%H:%M) timing: $*" >> $ev; return 0; }
filt() { grep -v -i "ivlam rout\|reading\|loaded\|loading\|deallocated"; }
# timing slices of the scenario sets
mkdir -p data/scenarios/timing
SCEN_ZERO=(earth_mars earth_venus earth_jupiter jupiter_moons leo_debris geo_iod geo_reloc earth_neo earth_comet oumuamua saturn_moons cislunar gto_geo)
SCEN_MREV=(jupiter_moons leo_debris geo_reloc earth_neo earth_comet saturn_moons gto_geo)
for s in $SCEN_ZERO; do
  [[ -f $D/timing/${s}_zero.bin ]] || $PY validation/slice_cases.py $D/${s}_zero.bin $D/timing/${s}_zero.bin 8 100000
  [[ -f $D/timing/${s}_zero_shuf.bin ]] || $PY validation/shuffle_cases.py $D/timing/${s}_zero.bin $D/timing/${s}_zero_shuf.bin 8
done
for s in $SCEN_MREV; do
  [[ -f $D/${s}_mrev.bin ]] || continue
  [[ -f $D/timing/${s}_mrev.bin ]] || $PY validation/slice_cases.py $D/${s}_mrev.bin $D/timing/${s}_mrev.bin 9 100000
  [[ -f $D/timing/${s}_mrev_shuf.bin ]] || $PY validation/shuffle_cases.py $D/timing/${s}_mrev.bin $D/timing/${s}_mrev_shuf.bin 9
done
echo "compiler,set,solver,min_ns,median_ns,q25_ns,q75_ns" > $out
for c in ${=COMPILERS:-clang gcc}; do
  for s in main hyperbolic nearpara longtof near180 near0 near360 nearsame; do
    quiet; CSV=1 lim ./build/same_$c time data/time_$s.bin 7 2>/dev/null | filt >> $out
    quiet; CSV=1 lim ./build/same1_$c time data/time_$s.bin 7 2>/dev/null | grep ivlam1 >> $out
  done
  for s in mrev1 mrev5 mrev20 mrev100 mrev1000 mrev100000; do
    quiet; CSV=1 lim ./build/same_$c mtime data/time_$s.bin 7 2>/dev/null | filt >> $out
  done
  for s in $SCEN_ZERO; do for v in zero zero_shuf; do
    quiet; CSV=1 lim ./build/same_$c time $D/timing/${s}_$v.bin 5 2>/dev/null | filt >> $out
    quiet; CSV=1 lim ./build/same1_$c time $D/timing/${s}_$v.bin 5 2>/dev/null | grep ivlam1 >> $out
  done; done
  for s in $SCEN_MREV; do for v in mrev mrev_shuf; do
    [[ -f $D/timing/${s}_$v.bin ]] || continue
    quiet; CSV=1 lim ./build/same_$c mtime $D/timing/${s}_$v.bin 5 2>/dev/null | filt >> $out
  done; done
done
echo "DONE $(date)" >> $out
[[ -n "$NO_EXTRA" ]] || { echo "== sensitivities (bench_sens, main set: g-lam vs ivLam2)"; quiet; lim ./build/bench_sens data/time_main.bin 7 2>/dev/null | filt
  echo "== multi-thread throughput (bench_threads, main set)"; quiet; lim ./build/bench_threads data/time_main.bin 8 2>/dev/null | filt
  echo "DONE $(date)"; } > $extra
