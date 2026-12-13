function m = glam_max_revolutions(r1, r2, tof, mu, retrograde)
%GLAM_MAX_REVOLUTIONS  Largest number of complete revolutions with a solution (0: direct only).
%   Returns -1 on invalid input.
if nargin < 4 || isempty(mu), mu = 1; end
if nargin < 5 || isempty(retrograde), retrograde = false; end
m = glam_mex('max_revolutions', r1, r2, tof, mu, double(retrograde));
end
