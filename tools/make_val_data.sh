#!/bin/zsh
# Package the data the Windows accuracy workflow (.github/workflows/windows-accuracy.yml) needs and
# that git does not hold: the 2.6 M constructed problems with their references and conditioning
# floors (data/val/<set>.bin, .ref.bin, .cond.bin) and the 60-digit derivative references converted
# for the C++ grader (data/val/sens_<family>.bin).
#   dist/val-data.tar          the files, at their paths below the repository root
#   data/val.SHA256SUMS        their checksums (committed; the workflow checks every file against it)
# Usage: zsh tools/make_val_data.sh            build both
#        zsh tools/make_val_data.sh upload     also attach the tar to the release "val-data" of this
#                                              repository (created if missing), replacing an older one
set -e
G="${0:A:h:h}"; cd "$G"
PY=${PY:-$G/env/lam/bin/python}
ST="$G/dist/val_stage"; T="$G/dist/val-data.tar"
rm -rf "${ST:?}"; mkdir -p "$ST/data/val"
for s in zero hyperbolic tof_zero near_singular_zero mrev tof_mrev near_singular_mrev; do
  cp data/val/$s.bin data/val/$s.ref.bin data/val/$s.cond.bin "$ST/data/val/"
done
for f in zero mrev near_singular hyperbolic tof; do "$PY" -I tools/sens_npz_to_bin.py data/val/sens_$f.npz "$ST/data/val/sens_$f.bin"; done
(cd "$ST" && find data/val -type f | LC_ALL=C sort | while IFS= read -r f; do
   printf '%s  %s\n' "$(shasum -a 256 "$f" | cut -c1-64)" "$f"; done) > data/val.SHA256SUMS
rm -f "$T"; (cd "$ST" && tar -cf "$T" data)
ls -la "$T"; wc -l < data/val.SHA256SUMS | xargs echo "files:"
if [[ $1 == upload ]]; then
  gh release view val-data > /dev/null 2>&1 || gh release create val-data --prerelease --title "val-data" \
    --notes "Data for the Windows accuracy workflow: the 2.6 M constructed problems and the derivative references (see tools/make_val_data.sh). Checksums: data/val.SHA256SUMS."
  gh release upload val-data "$T" --clobber
  echo "uploaded to release val-data"
fi
