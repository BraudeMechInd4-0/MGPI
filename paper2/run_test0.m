function run_test0(mode, suffix, deadline)
%RUN_TEST0  Test 0 rerun (plan v3, section 7 step 3): fixed basis (recurrence),
% three arms at even and odd node counts, all arcs.
%
%   run_test0('smoke')   short arcs (nrev 0): LEO, HEO, GEO and 20 hard -> test0v3_smoke/
%   run_test0('full')    all 2,500 arcs                              -> test0v3/
%   (under reference v2 the folders get '_refv2'; run_test0(mode, suffix) adds a suffix;
%   run_test0('full', '', '2026-12-10 08:30') starts no arc after that time; rerun to resume)
%
% Arms (picard_methods): least-squares MCPI (= run_test0's "MCPI"), MGPI 0.5, and
% interpolating MCPI (third arm, added 2026-12-03: exact interpolation on CGL nodes,
% Clenshaw-Curtis collocation). Node counts {8 9 12 13 16 17 24 25}
% (even counts as in Test 0, odd counts one more), delta {4 8 16 32}, strict rule
% (AbsTol 1e-9, RelTol 0, maxIter 2000), floor 3e-8 km recorded in the rows.
% Every arm runs at every count, so the folder is self-contained; least-squares
% MCPI does not use the Gegenbauer code, so its even-count rows must reproduce
% Test 0's "MCPI" rows (checked by compare_test0_basis).
% Resumable: existing arc files are skipped.
%
% Runtime estimate (plan v3, from Test 0's own counts): about 34.5 h on 4 workers
% (references 11.4 h, integration about 15.5 h for two arms, about 7.5 h for the third).

if nargin < 1, mode = 'smoke'; end
root = paper2_paths();
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');
arcs = S.arcs;

cells = picard_methods(["least-squares MCPI" "MGPI0.5" "interpolating MCPI"]);
Ns = [8 9 12 13 16 17 24 25];
opts = struct('floor_km', 3e-8);
if nargin >= 3 && ~isempty(deadline), opts.deadline = datetime(deadline); end   % no arc started after it

switch mode
    case 'smoke'
        idx = [];
        for rg = ["LEO" "HEO" "hard" "GEO"]
            idx(end+1) = find(string({arcs.regime}) == rg & [arcs.nrev] == 0, 1); %#ok<AGROW>
        end
        hard0 = find(string({arcs.regime}) == "hard" & [arcs.nrev] == 0);   % so the fits have events
        idx = unique([idx, hard0(1:20)]);
        out = 'test0v3_smoke';
    case 'full'
        idx = 1:numel(arcs);
        out = 'test0v3';
    otherwise
        error('run_test0: mode ''smoke'' or ''full''');
end
% reference v2 (Encke, 2026-12-09): new folder, never resumed into the v1 results;
% every row stores the segment end state (x_end)
if reference_study() == "v2", out = [out '_refv2']; end
if nargin >= 2 && ~isempty(suffix), out = [out suffix]; end
t = tic;
run_reference_started(out, idx, cells, [4 8 16 32], Ns, opts);
fprintf('run_test0(%s): %d arcs in %.0f s\n', mode, numel(idx), toc(t));
end
