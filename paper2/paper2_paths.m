function root = paper2_paths()
%PAPER2_PATHS  Put the paper2 and Solvers folders on the path, and check that the
% third-party dependencies are reachable.
%
%   root = paper2_paths()   returns the repository root. Paper 2's outputs go to
%                           <root>/paper2/results/.
%
% The dependencies (OPQ: gauss, globatto, r_jacobi, chri1; matlab2tikz; table2latex) are
% not part of this repository. Put them on the path first, with setup_matlab_paths.m
% (see README.md), or place them in the repository root as OPQ/, matlab2tikz/ and
% table2latex/, where they are found automatically.

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(here, fullfile(root, 'Solvers'));
for d = {'OPQ', 'matlab2tikz', 'table2latex'}
    p = fullfile(root, d{1});
    if isfolder(p), addpath(genpath(p)); end
end
need = {'gauss', 'globatto', 'r_jacobi', 'chri1', 'matlab2tikz', 'table2latex'};
miss = need(~cellfun(@(f) exist(f, 'file') > 0, need));
if ~isempty(miss)
    error('paper2_paths:missing', ['not on the MATLAB path: %s. Download the dependencies ' ...
        'listed in README.md and run setup_matlab_paths first.'], strjoin(miss, ', '));
end
end
