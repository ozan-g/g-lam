#!/bin/zsh
# Build glam_mex.mex, with the tables, for GNU Octave (project-local Octave in env/octave). In MATLAB instead run glam_build.
set -e
G="${0:A:h:h}"; O="${GLAM_OCTAVE:-$G/env/octave}"
[[ -f "$G/env.sh" ]] && source "$G/env.sh"
cd "$G/matlab"
# Octave >= 9 requires this marker, which mkoctfile normally generates (mkoctfile itself breaks
# on paths that contain a space, so we call the compiler directly).
printf 'extern "C" { extern const int __octave_mex_soversion__; const int __octave_mex_soversion__ = 1; }\n' > "$G/build/octave_soversion.cpp"
isa=(-ffp-contract=off); [[ "$(uname -m)" == x86_64 ]] && isa+=(-mavx2 -mfma)
for f in glam_isa glam_direct; do
  clang++ -std=c++17 -O2 -fPIC $isa -DGLAM_TABLE_DIR="\"$G/src/direct\"" -c "$G/src/$f.cpp" -o "$G/build/octave_$f.o"
done
clang++ -std=c++17 -O2 -fPIC -DGLAM_USE_TABLES -I"$O/include/octave-10.3.0/octave" -I"$O/include" -I"$G/include" -bundle -undefined dynamic_lookup \
  glam_mex.cpp "$G/src/glam_tables.cpp" "$G/build/octave_glam_isa.o" "$G/build/octave_glam_direct.o" "$G/build/octave_soversion.cpp" -o glam_mex.mex -L"$O/lib/octave/10.3.0" -loctmex
# run the tests:  OCTAVE_HOME="$O" "$O/bin/octave-cli" --norc --eval glam_test
