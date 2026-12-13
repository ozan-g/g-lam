function [v1, v2, J, H, status] = glam_sensitivities(r1, r2, tof, mu, M, branch, order, retrograde)
%GLAM_SENSITIVITIES  Lambert solution with exact first- and second-order sensitivities.
%   [v1, v2, J, H] = glam_sensitivities(r1, r2, tof, mu, M, branch, order, retrograde)
%   z = [v1; v2] (6), y = [r1; r2; tof] (7).
%   J(j, i) = dz_j / dy_i  (6x7, or 6x7xn);  H(j, i, k) = d2z_j / dy_i dy_k  (6x7x7, or 6x7x7xn).
%   order = 1 returns H = [] (cheaper). With a status output no error is thrown.
if nargin < 4 || isempty(mu), mu = 1; end
if nargin < 5 || isempty(M), M = 0; end
if nargin < 6 || isempty(branch), branch = 'long'; end
if nargin < 7 || isempty(order), order = 2; end
if nargin < 8 || isempty(retrograde), retrograde = false; end
[v1, v2, J, H, status] = glam_mex('sens', r1, r2, tof, mu, M, glam_branch(branch), order, double(retrograde));
if nargout < 5, glam_raise(status); end
end
