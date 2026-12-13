#!/bin/zsh
# Build glam_mex.mex for GNU Octave (project-local Octave in env/octave). In MATLAB instead run:
#   >> mex -O CXXFLAGS="$CXXFLAGS -std=c++17" glam_mex.cpp
set -e
G="${0:A:h:h}"; O="${GLAM_OCTAVE:-$G/env/octave}"
[[ -f "$G/env.sh" ]] && source "$G/env.sh"
cd "$G/matlab"
# Octave >= 9 requires this marker, which mkoctfile normally generates (mkoctfile itself breaks
# on paths that contain a space, so we call the compiler directly).
printf 'extern "C" { extern const int __octave_mex_soversion__; const int __octave_mex_soversion__ = 1; }\n' > "$G/build/octave_soversion.cpp"
clang++ -std=c++17 -O2 -fPIC -I"$O/include/octave-10.3.0/octave" -I"$O/include" -I"$G/include" -bundle -undefined dynamic_lookup \
  glam_mex.cpp "$G/build/octave_soversion.cpp" -o glam_mex.mex -L"$O/lib/octave/10.3.0" -loctmex
# run the tests:  OCTAVE_HOME="$O" "$O/bin/octave-cli" --norc --eval glam_test
