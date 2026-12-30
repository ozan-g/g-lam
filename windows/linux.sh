#!/bin/sh
# The benchmark of windows/ on Linux, x86-64: every solver built by the system's GCC and Clang, timed on one core.
#   sudo apt install g++ gfortran clang cmake ninja-build curl unzip      (or your distribution's names)
#   sh windows/linux.sh [--quick] [step ...]          default: build unittest tables time extra acc
# Nothing is installed. Everything goes to ~/glam_bench (or $GLAM_W), about 1 GB; delete it afterwards. The other solvers
# are downloaded from their authors' sites (windows/downloads.txt). Results: one file, g-lam-results-<computer>-<date>.tar.gz.
set -eu
KIT=$(cd "$(dirname "$0")/.." && pwd)
export GLAM_W="${GLAM_W:-$HOME/glam_bench}"
case $GLAM_W in *" "*) echo "GLAM_W must not contain spaces: GCC cannot handle them" >&2; exit 1;; esac
[ "${1:-}" = --quick ] && { export GLAM_QUICK=1; shift; }
for t in g++ gfortran clang++ cmake curl unzip timeout; do command -v $t > /dev/null || { echo "missing: $t (see the first lines of this file)" >&2; exit 1; }; done
[ "$(uname -m)" != x86_64 ] || grep -q avx2 /proc/cpuinfo || { echo "this processor has no AVX2: the comparison is not set up for it" >&2; exit 1; }
O=$GLAM_W/out; rm -rf "$O"; mkdir -p "$GLAM_W/dl" "$GLAM_W/baselines" "$O/logs"
ln -sfn "$KIT" "$GLAM_W/repo"

echo "== downloads"
grep -v '^#' "$KIT/windows/downloads.txt" | tr -d '\r' | while IFS='|' read -r url file sha dir; do
  url=$(echo $url); file=$(echo $file); sha=$(echo $sha); dir=$(echo $dir)
  [ -n "$dir" ] || continue   # a compiler for Windows
  f=$GLAM_W/dl/$file
  check() { echo "$sha  $f" | { sha256sum -c - 2> /dev/null || shasum -a 256 -c -; } > /dev/null 2>&1; }
  [ -f "$f" ] && check || { echo "   $file"; curl -sSL --fail --retry 4 -o "$f" "$url"; check || { echo "wrong checksum: $file" >&2; exit 1; }; }
  [ -d "$GLAM_W/baselines/$dir" ] || { mkdir -p "$GLAM_W/tmp.$$"; unzip -q "$f" -d "$GLAM_W/tmp.$$"; mv "$GLAM_W/tmp.$$" "$GLAM_W/baselines/$dir"; }
done

{ echo "g-lam $(sed -n 's/.*GLAM_VERSION_STRING "\(.*\)".*/\1/p' "$KIT/include/glam/version.hpp" | head -1), $(date)"; uname -a
  lscpu 2> /dev/null || true; g++ --version | head -1; gfortran --version | head -1; clang++ --version | head -1
  cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor 2> /dev/null || true; uptime; } > "$O/sysinfo.txt"

[ $# -gt 0 ] || set -- build unittest tables time extra acc
bad=
for s in "$@"; do
  case $s in tables|time|extra) L="${s}_gcc ${s}_clang";; *) L=$s;; esac
  for step in $L; do
    echo "== $step   $(date +%T)"
    P=; case $step in time_*|tables_*) command -v taskset > /dev/null && [ "$(nproc)" -ge 4 ] && P="taskset -c 2";; esac   # one core
    $P sh "$KIT/windows/bench.sh" $step > "$O/logs/$step.txt" 2> "$O/logs/$step.err.txt" || bad="$bad $step"
    tail -n 25 "$O/logs/$step.txt"
    [ $step != build ] || grep -q "BUILD OK" "$O/logs/build.txt" || { tail -n 40 "$O/logs/build.err.txt" >&2; exit 1; }
  done
done
Z=g-lam-results-$(hostname | cut -d. -f1)-$(date +%Y%m%d-%H%M).tar.gz
tar -czf "$Z" -C "$GLAM_W" out
echo; [ -z "$bad" ] || echo "steps with problems:$bad"
echo "Finished. All results are in $(pwd)/$Z"
[ -z "$bad" ]
