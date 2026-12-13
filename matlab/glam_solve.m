function [v1, v2, status] = glam_solve(r1, r2, tof, mu, M, branch, retrograde)
%GLAM_SOLVE  Solve Lambert's problem with g-lam.
%   [v1, v2] = glam_solve(r1, r2, tof)                 zero-revolution, mu = 1, prograde
%   [v1, v2] = glam_solve(r1, r2, tof, mu, M, branch, retrograde)
%   [v1, v2, status] = glam_solve(...)                 no error is thrown; check status instead
%
%   r1, r2      3x1 position vectors (or 3xn for n problems in one call)
%   tof         time of flight > 0 (scalar or 1xn), in the time unit implied by mu
%   mu          gravitational parameter (default 1), e.g. 398600.4418 km^3/s^2 for the Earth
%   M           complete revolutions (default 0)
%   branch      'long' (default; larger semi-major axis) or 'short', used for M >= 1
%   retrograde  false (default): motion counter-clockwise about +z
%   status      1xn: 0 solved, 1 no solution for this M, 2 invalid input, 3 degenerate geometry
%               (r1, r2 collinear), 4 not converged. Failed problems return NaN velocities.
%
%   Example (Curtis, Example 5.2):
%     [v1, v2] = glam_solve([5000; 10000; 2100], [-14600; 2500; 7000], 3600, 398600)
if nargin < 4 || isempty(mu), mu = 1; end
if nargin < 5 || isempty(M), M = 0; end
if nargin < 6 || isempty(branch), branch = 'long'; end
if nargin < 7 || isempty(retrograde), retrograde = false; end
[v1, v2, status] = glam_mex('solve', r1, r2, tof, mu, M, glam_branch(branch), double(retrograde));
if nargout < 3, glam_raise(status); end
end
