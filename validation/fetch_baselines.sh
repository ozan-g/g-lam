#!/bin/sh
# Fetch the third-party Lambert solvers used by the benchmark harness, at the exact versions used
# for the published results. They are not redistributed with g-lam (their licences differ: see
# THIRD_PARTY.md). Downloads ~150 MB into baselines/ (ivLam1's 68 MB coefficient set included).
# Usage: sh validation/fetch_baselines.sh        (needs git, curl, unzip, shasum or sha256sum)
set -e
cd "$(dirname "$0")/.."
mkdir -p baselines && cd baselines
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
get() {  # get <url> <file> <sha256>
  [ -f "$2" ] || curl -L --fail -o "$2" "$1"
  [ "$(sha "$2")" = "$3" ] || { echo "checksum mismatch for $2"; exit 1; }
}
clone() {  # clone <url> <dir> <commit>
  [ -d "$2/.git" ] || git clone -q "$1" "$2"
  (cd "$2" && git fetch -q origin && git checkout -q "$3")
}
clone https://github.com/jacobwilliams/Fortran-Astrodynamics-Toolkit.git fat a6da9b0
clone https://github.com/esa/kep3.git kep3 88ffe15
clone https://github.com/jorgepiloto/lamberthub.git lamberthub 5010709
clone https://github.com/CelesTrak/fundamentals-of-astrodynamics.git vallado 8605af6
# solver survey 2026-11-27 (build_survey.sh, docs/solver_survey.md). The three Abdelkhalik-lab
# repositories carry no licence file: used for private benchmarking only, never redistributed.
mkdir -p survey
clone https://github.com/Ossama-Abdelkhalik-Lab/ConfluentContour.git survey/ConfluentContour 8b0194aea4e4
clone https://github.com/Ossama-Abdelkhalik-Lab/EXCALI.git survey/EXCALI 6e519442c420
# the version compared with g-lam 2.1 (validation/v21/compare.sh)
clone https://github.com/Ossama-Abdelkhalik-Lab/EXCALI.git survey/EXCALI-5eea3af 5eea3af
clone https://github.com/Ossama-Abdelkhalik-Lab/Exact-Solution-Comparison.git survey/Exact-Solution-Comparison 1827e073104b
clone https://github.com/rodyo/FEX-Lambert.git survey/FEX-Lambert f220826e6ac6
# added for g-lam 2.0 (December 2026): Fastlambert 0.2.0, MIT licence
clone https://github.com/lundeen06/fastlambert.git fastlambert ffe5dfceb12e4a22f618dec096c644de1475985b
mkdir -p ivlam2 ivlam250 ivlam1/code ivlam1/coeffs
get https://zenodo.org/api/records/5196639/files/ivLamV2p41_738416p65617.zip/content ivlam2/ivlam2.zip \
    7deeb8611f109563a9c43a32c581c62ba35a596936556d219534a9334ff9b703
get https://zenodo.org/api/records/18102116/files/ivLamV2p50_739981p74401.zip/content ivlam250/ivlam250.zip \
    bf5e3498b5ca2255ad6b051143fd47d8d619122dcaa6285a9e99f8e4731c4fcd
get https://zenodo.org/api/records/3479924/files/ivLamV1p06_737712p63970.zip/content ivlam1/ivLamV1p06_737712p63970.zip \
    0b416191b377236e616bb761fdd9bd944fa16df5efb0e971d8422da896e0de73
get https://zenodo.org/api/records/3479924/files/ivLam_ceoffs_hiRes_0revOnly.zip/content ivlam1/ivLam_ceoffs_hiRes_0revOnly.zip \
    5997d4464cb4107e7cb03a2cb9fdf441ff1c82083b570f23f44ee968f5f4db5c
[ -d ivlam2/ivLamV2p41_738416p65617 ] || (cd ivlam2 && unzip -q ivlam2.zip)
[ -d ivlam250/ivLamV2p50_739981p74401 ] || (cd ivlam250 && unzip -q ivlam250.zip)
[ -d ivlam1/code/ivLamV1p06_737712p63970 ] || (cd ivlam1/code && unzip -q ../ivLamV1p06_737712p63970.zip)
[ -d ivlam1/coeffs/ivLam_ceoffs_hiRes_0revOnly ] || (cd ivlam1/coeffs && unzip -q ../ivLam_ceoffs_hiRes_0revOnly.zip)
echo "baselines ready"
