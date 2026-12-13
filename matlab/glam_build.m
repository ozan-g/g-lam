function glam_build()
%GLAM_BUILD  Compile the g-lam MEX gateway (MATLAB or GNU Octave). Run from this folder.
here = fileparts(mfilename('fullpath'));
inc = fullfile(here, '..', 'include');
src = fullfile(here, 'glam_mex.cpp');
if exist('OCTAVE_VERSION', 'builtin')
    mkoctfile('--mex', '-O', ['-I' inc], '-o', fullfile(here, 'glam_mex'), src);
else
    mex('-O', ['-I' inc], 'CXXFLAGS=$CXXFLAGS -std=c++17', '-outdir', here, src);
end
fprintf('built glam_mex for %s\n', version);
end
