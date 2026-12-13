function [v1, v2, M, branch] = glam_solve_all(r1, r2, tof, mu, Mmax, retrograde)
%GLAM_SOLVE_ALL  Every Lambert solution with 0..Mmax complete revolutions.
%   [v1, v2, M, branch] = glam_solve_all(r1, r2, tof, mu, Mmax, retrograde)
%   Columns are ordered M = 0, (1, short), (1, long), (2, short), ...; branch is 0 for M = 0,
%   -1 for the short-period (smaller semi-major axis) and +1 for the long-period solution.
%   Fewer than 2*Mmax+1 columns are returned if tof does not allow Mmax revolutions.
if nargin < 4 || isempty(mu), mu = 1; end
if nargin < 5 || isempty(Mmax), Mmax = 10; end
if nargin < 6 || isempty(retrograde), retrograde = false; end
[v1, v2, M, branch, status] = glam_mex('solve_all', r1, r2, tof, mu, Mmax, double(retrograde));
glam_raise(status);
end
