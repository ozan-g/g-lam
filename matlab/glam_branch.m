function b = glam_branch(branch)
%GLAM_BRANCH  (internal) 'long' -> +1 (larger semi-major axis), 'short' -> -1, or a numeric +-1.
if ischar(branch) || isstring(branch)
    switch lower(char(branch))
        case 'long', b = 1;
        case 'short', b = -1;
        otherwise, error('glam:invalidInput', 'branch must be ''long'' or ''short''');
    end
elseif isnumeric(branch) && isscalar(branch) && any(branch == [-1 0 1])   % 0 (M = 0, as returned by glam_solve_all) is accepted
    b = double(branch); if b == 0, b = 1; end
else
    error('glam:invalidInput', 'branch must be ''long'', ''short'', +1 or -1');
end
end
