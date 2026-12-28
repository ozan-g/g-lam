function fails = glam_test()
% GLAM_TEST  g-lam MATLAB/Octave interface tests. Run from this folder after building glam_mex.
fails = 0;
r1 = [1; 0; 0]; r2 = [0.3; 1.2; 0.1];
[v1, v2] = glam_solve(r1, r2, 3.0);
% independent check: propagate (r1, v1) for tof with a universal-variable Kepler solver
rp = kepler_prop(r1, v1, 3.0);
e = norm(rp - r2) / norm(r2); ok = e < 1e-12; fails = fails + ~ok;
fprintf('%s zero-rev solve, propagation check %.1e\n', pf(ok), e);
% batch == single
R1 = repmat(r1, 1, 5); R2 = repmat(r2, 1, 5);
[b1, b2, st] = glam_solve(R1, R2, 3.0 * ones(1, 5));
ok = all(st == 0) && isequal(b1(:, 3), v1); fails = fails + ~ok; fprintf('%s batch == single\n', pf(ok));
% multi-rev both branches propagate correctly
[l1, ~] = glam_solve(r1, r2, 60, 1, 3, 'long'); [s1, ~] = glam_solve(r1, r2, 60, 1, 3, 'short');
e = max(norm(kepler_prop(r1, l1, 60) - r2), norm(kepler_prop(r1, s1, 60) - r2)) / norm(r2);
ok = e < 1e-10 && norm(l1 - s1) > 1e-6; fails = fails + ~ok; fprintf('%s multi-rev branches, propagation check %.1e\n', pf(ok), e);
% solve_all matches individual solves
[A1, A2, AM, AB] = glam_solve_all(r1, r2, 60, 1, 20);
ok = true;
for i = 1:numel(AM)
    if AM(i) == 0, [x1, x2] = glam_solve(r1, r2, 60); else, [x1, x2] = glam_solve(r1, r2, 60, 1, AM(i), AB(i)); end
    ok = ok && isequal(x1, A1(:, i)) && isequal(x2, A2(:, i));
end
fails = fails + ~ok; fprintf('%s solve_all (%d solutions) == individual solves\n', pf(ok), numel(AM));
% sensitivities vs central differences
y0 = [r1; r2; 3.0]; h = 1e-6;
[~, ~, J, H] = glam_sensitivities(r1, r2, 3.0);
Jn = zeros(6, 7); Hn = zeros(6, 7, 7);
for i = 1:7
    dy = zeros(7, 1); dy(i) = h;
    [p1, p2] = glam_solve(y0(1:3) + dy(1:3), y0(4:6) + dy(4:6), y0(7) + dy(7));
    [m1, m2] = glam_solve(y0(1:3) - dy(1:3), y0(4:6) - dy(4:6), y0(7) - dy(7));
    Jn(:, i) = ([p1; p2] - [m1; m2]) / (2 * h);
    [~, ~, Jp] = glam_sensitivities(y0(1:3) + dy(1:3), y0(4:6) + dy(4:6), y0(7) + dy(7), 1, 0, 'long', 1);
    [~, ~, Jm] = glam_sensitivities(y0(1:3) - dy(1:3), y0(4:6) - dy(4:6), y0(7) - dy(7), 1, 0, 'long', 1);
    Hn(:, :, i) = (Jp - Jm) / (2 * h);
end
eJ = max(abs(J(:) - Jn(:))) / max(abs(J(:))); eH = max(abs(H(:) - Hn(:))) / max(abs(H(:)));
ok = eJ < 1e-8 && eH < 1e-7; fails = fails + ~ok; fprintf('%s sensitivities vs differences: J %.1e, H %.1e\n', pf(ok), eJ, eH);
% no-solution reporting
[~, ~, st] = glam_solve(r1, r2, 3.0, 1, 5); ok = st == 1; fails = fails + ~ok; fprintf('%s no-solution status\n', pf(ok));
% errors carry identifiers
ok = false; try, glam_solve(r1, r2, 3.0, 1, 5); catch err, ok = strcmp(err.identifier, 'glam:noSolution'); end
fails = fails + ~ok; fprintf('%s glam:noSolution error\n', pf(ok));
ok = false; try, glam_solve(r1, -2 * r1, 3.0); catch err, ok = strcmp(err.identifier, 'glam:degenerateGeometry'); end
fails = fails + ~ok; fprintf('%s glam:degenerateGeometry error\n', pf(ok));
% retrograde must be true or false: text once counted as true
ok = true;
for bad = {'n', 'no', 2, NaN}
    c = false; try, glam_solve(r1, r2, 3.0, 1, 0, 'long', bad{1}); catch err, c = strcmp(err.identifier, 'glam:input'); end
    ok = ok && c;
end
fails = fails + ~ok; fprintf('%s retrograde must be true or false\n', pf(ok));
[~, ~, st] = glam_solve([r1, r1], [r2, r2], [3.0, -1]); ok = isequal(st, [0, 2]); fails = fails + ~ok; fprintf('%s batch status\n', pf(ok));
% feasibility helpers
m = glam_max_revolutions(r1, r2, 60); t = glam_minimum_tof(r1, r2, m); t2 = glam_minimum_tof(r1, r2, m + 1);
ok = m >= 1 && t <= 60 && t2 > 60; fails = fails + ~ok; fprintf('%s max_revolutions / minimum_tof (M = %d)\n', pf(ok), m);
% high-precision references (tests/data/reference.csv)
fails = fails + reference_check();
if fails == 0, disp('ALL PASSED'); else, fprintf('%d FAILED\n', fails); end
end

function f = reference_check()
here = fileparts(mfilename('fullpath'));
fid = fopen(fullfile(here, '..', 'tests', 'data', 'reference.csv'));
if fid < 0, fprintf('SKIP reference data not found\n'); f = 0; return; end
line = fgetl(fid); while ischar(line) && (isempty(line) || line(1) == '#'), line = fgetl(fid); end  % header
C = textscan(fid, ['%s' repmat(' %f', 1, 17)], 'Delimiter', ',');
fclose(fid);
D = [C{2:end}]; n = size(D, 1);
M = D(:, 1); br = D(:, 2); ex = D(:, 3); X = D(:, 4:end);
worst = 0; bad = 0;
for i = 1:n
    [a, b, st] = glam_solve(X(i, 1:3)', X(i, 4:6)', X(i, 7), 1, M(i), br(i));
    if ~ex(i), bad = bad + (st ~= 1); continue; end
    e = max(norm(a - X(i, 8:10)') / norm(X(i, 8:10)), norm(b - X(i, 11:13)') / norm(X(i, 11:13)));
    worst = max(worst, e / X(i, 14)); bad = bad + (st ~= 0 || e > X(i, 14));
end
f = bad > 0;
fprintf('%s %d high-precision reference rows, worst error/tolerance %.3f\n', pf(~f), n, worst);
end

function s = pf(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end

function r = kepler_prop(r0, v0, dt)
% universal-variable propagation (mu = 1), bisection-safeguarded Newton
r0m = norm(r0); a = 2 / r0m - dot(v0, v0); rv = dot(r0, v0);
F = @(chi) rv * chi^2 * C(a * chi^2) + (1 - a * r0m) * chi^3 * S(a * chi^2) + r0m * chi - dt;
lo = 0; hi = 1; while F(hi) < 0, lo = hi; hi = 2 * hi; end
for k = 1:300, mid = (lo + hi) / 2; if F(mid) < 0, lo = mid; else, hi = mid; end, end
chi = (lo + hi) / 2; z = a * chi^2;
f = 1 - chi^2 / r0m * C(z); g = dt - chi^3 * S(z); r = f * r0 + g * v0;
end
function c = C(z)
if z > 1e-6, c = (1 - cos(sqrt(z))) / z; elseif z < -1e-6, c = (cosh(sqrt(-z)) - 1) / (-z); else, c = 1/2 - z/24 + z^2/720; end
end
function s = S(z)
if z > 1e-6, s = (sqrt(z) - sin(sqrt(z))) / z^1.5; elseif z < -1e-6, s = (sinh(sqrt(-z)) - sqrt(-z)) / (-z)^1.5; else, s = 1/6 - z/120 + z^2/5040; end
end
