function glam_raise(status)
%GLAM_RAISE  (internal) Throw the error for the first non-zero status code.
k = find(status ~= 0, 1);
if isempty(k), return; end
ids = {'glam:noSolution', 'glam:invalidInput', 'glam:degenerateGeometry', 'glam:notConverged'};
s = status(k);
if s >= 1 && s <= 4, id = ids{s}; else, id = 'glam:error'; end
n = sum(status ~= 0);
if numel(status) > 1
    error(id, 'g-lam: %d of %d problems failed; first (problem %d): %s. Request the status output to handle failures per problem.', ...
          n, numel(status), k, glam_mex('status_string', s));
else
    error(id, 'g-lam: %s', glam_mex('status_string', s));
end
end
