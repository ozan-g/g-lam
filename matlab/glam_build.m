function glam_build(varargin)
%GLAM_BUILD  Compile the g-lam MEX gateway (MATLAB or GNU Octave). Run from this folder.
%   glam_build              with the solution tables (glam_mex.<ext> grows by about 8 MB)
%   glam_build('notables')  the solver of the C++ headers only: one file to compile, slower solves
%   If the tables cannot be built, glam_build says why and builds without them. The answers agree to rounding either way.
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
octave = exist('OCTAVE_VERSION', 'builtin') ~= 0;
tables = ~any(strcmp(varargin, 'notables'));
if tables
    work = tempname(); mkdir(work);
    try
        build_tables(here, root, work, octave);
    catch err
        warning('glam:tables', 'the tables could not be built (%s); building without them', err.message);
        tables = false;
    end
    clean_up(work);
end
if ~tables
    if octave
        compile_octave({'--mex', '-O', ['-I' fullfile(root, 'include')], '-o', fullfile(here, 'glam_mex'), fullfile(here, 'glam_mex.cpp')});
    else
        mex('-O', ['-I' fullfile(root, 'include')], 'CXXFLAGS=$CXXFLAGS -std=c++17', '-outdir', here, fullfile(here, 'glam_mex.cpp'));
    end
end
clear glam_mex
how = {'without', 'with'};
fprintf('built glam_mex for %s, %s the tables\n', version, how{1 + tables});
end

function build_tables(here, root, work, octave)
% The solver files need AVX2 and FMA on x86-64 (used only after a check of the processor); the others must not have them.
msvc = false;
if octave, x86 = ~isempty(regexp(computer(), 'x86_64|amd64', 'once'));
else, x86 = any(strcmp(computer('arch'), {'win64', 'glnxa64', 'maci64'})); end
if ~octave && ispc
    c = mex.getCompilerConfigurations('C++', 'Selected');
    msvc = ~isempty(c) && strcmp(c(1).Manufacturer, 'Microsoft');
end
src = strrep(fullfile(root, 'src'), '\', '/');
% small files that include the real ones: a path with spaces needs no quoting then
if msvc
    write_arrays(src, work);
    direct = '#define GLAM_TABLE_ARRAYS';
else
    direct = sprintf('#define GLAM_TABLE_DIR "%s/direct"', src);
end
put(fullfile(work, 'solver_direct.cpp'), sprintf('%s\n#include "%s/glam_direct.cpp"\n', direct, src));
put(fullfile(work, 'solver_isa.cpp'), sprintf('#include "%s/glam_isa.cpp"\n', src));
put(fullfile(work, 'choose.cpp'), sprintf('#define GLAM_USE_TABLES\n#include "%s/glam_tables.cpp"\n', src));
put(fullfile(work, 'glam_mex.cpp'), sprintf('#define GLAM_USE_TABLES\n#include "%s/glam_mex.cpp"\n', strrep(here, '\', '/')));
if msvc
    base = '/std:c++17'; isa = '/std:c++17 /arch:AVX2';
else
    base = '-std=c++17 -ffp-contract=off'; isa = base;
    if x86, isa = [isa ' -mavx2 -mfma']; end
end
names = {'solver_direct', 'solver_isa', 'choose'}; flags = {isa, isa, base};
if msvc, names{end + 1} = 'arrays'; flags{end + 1} = base; end
objects = cell(1, numel(names));
for i = 1:numel(names)
    file = fullfile(work, [names{i} '.cpp']);
    if octave
        objects{i} = fullfile(work, [names{i} '.o']);
        compile_octave({'-c', '-o', objects{i}, file}, flags{i});
    else
        ext = 'o'; if ispc, ext = 'obj'; end
        objects{i} = fullfile(work, [names{i} '.' ext]);
        mex('-c', '-O', variable(msvc, flags{i}), '-outdir', work, file);
    end
end
file = fullfile(work, 'glam_mex.cpp');
if octave
    compile_octave([{'--mex', '-o', fullfile(here, 'glam_mex'), file}, objects], base);
else
    mex('-O', variable(msvc, base), '-outdir', here, file, objects{:});
end
end

function compile_octave(args, flags)
old = getenv('CXXFLAGS');
if nargin > 1
    if isempty(old), have = strtrim(mkoctfile('-p', 'CXXFLAGS')); else, have = old; end
    setenv('CXXFLAGS', [have ' -O2 ' flags]);
end
[~, status] = mkoctfile(args{:});
if nargin > 1
    if isempty(old), unsetenv('CXXFLAGS'); else, setenv('CXXFLAGS', old); end
end
if status ~= 0, error('glam:build', 'the compiler failed on %s', args{end}); end
end

function s = variable(msvc, flags)
if msvc, s = ['COMPFLAGS=$COMPFLAGS ' flags]; else, s = ['CXXFLAGS=$CXXFLAGS ' flags]; end
end

function write_arrays(src, work)
% Microsoft's compiler cannot include a binary file: the tables become arrays, as cmake/embed_table.cmake writes them.
name = {'zero', 'm1', 'm2', 'm3', 'half'}; file = {'zero', 'm1', 'm2', 'm3up', 'half'}; pad = [2 4 4 4 0];
out = fopen(fullfile(work, 'arrays.cpp'), 'w');
if out < 0, error('glam:build', 'cannot write to %s', work); end
fprintf(out, '#include "%s/glam_table_arrays.hpp"\n', src);
for i = 1:5
    in = fopen(sprintf('%s/direct/%s.bin', src, file{i}), 'r');
    if in < 0, fclose(out); error('glam:build', 'missing table file %s.bin', file{i}); end
    w = fread(in, [2, Inf], '*uint32', 0, 'ieee-le'); fclose(in);
    fprintf(out, 'extern "C" alignas(64) const std::uint64_t glam_table_%s[] = {\n', name{i});
    fprintf(out, '%s', repmat('0x0,', 1, pad(i)));  % puts the cells on a 64-byte boundary
    fprintf(out, '0x%08x%08x,\n', w([2 1], :));
    fprintf(out, '};\n');
end
fclose(out);
end

function put(name, text)
f = fopen(name, 'w');
if f < 0, error('glam:build', 'cannot write %s', name); end
fprintf(f, '%s', text); fclose(f);
end

function clean_up(work)
f = dir(work);
for i = 1:numel(f), if ~f(i).isdir, delete(fullfile(work, f(i).name)); end, end
rmdir(work);
end
