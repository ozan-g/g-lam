function t = glam_minimum_tof(r1, r2, M, mu, retrograde)
%GLAM_MINIMUM_TOF  Minimum time of flight for M >= 1 complete revolutions (NaN on invalid input).
if nargin < 4 || isempty(mu), mu = 1; end
if nargin < 5 || isempty(retrograde), retrograde = false; end
t = glam_mex('minimum_tof', r1, r2, 1, mu, M, double(retrograde));
end
