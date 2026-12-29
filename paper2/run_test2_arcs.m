function idx = run_test2_arcs(mode)
%RUN_TEST2_ARCS  Test 2 on real arcs (plan v3, section 4): the nodes x weights
% 2x2 on whole Test 0 arcs, reference-started, every node count 6 to 32.
%
%   run_test2_arcs('smoke')   2 arcs (one HEO, one hard, nrev 0), node counts [8 9 16 17]
%   run_test2_arcs('full')    50 arcs: 20 HEO, 20 hard, 4 LEO, 3 MEO, 3 GEO
%                             (random, fixed seed 2027), node counts 6:32
%
% Cells (all with accurately evaluated bases: Chebyshev cos form, Legendre by the
% recurrence):
%   least-squares MCPI  CGL nodes, Chebyshev-measure weights (matched), Chebyshev basis
%   CGL/CC     CGL nodes, measure-1 weights (Clenshaw-Curtis), Chebyshev basis
%   LGL/Cheb   LGL nodes, Chebyshev-measure interpolatory weights, Legendre basis
%   MGPI0.5    LGL nodes, Legendre weights (matched, measure 1), Legendre basis
%   interpolating MCPI  reference: CGL nodes, exact interpolation (Clenshaw-Curtis
%              collocation), Chebyshev basis; not part of the 2x2 (cells: picard_methods)
% delta {4 8 16 32}, strict rule, floor 3e-8 km. Also, per segment and cell, one
% Picard step started from the reference at the nodes (e_end_1, e_nodes_1): it
% isolates the endpoint quadrature from the coupling. The selection of segments by
% H_s decade and the crossing group are made in analyze_test2.
% Output: paper2/results/test2_arcs[_smoke]/. Resumable.
% Runtime estimate (full): about 3.75 h on 4 workers (5 cells).

if nargin < 1, mode = 'smoke'; end
root = paper2_paths();
S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');
arcs = S.arcs;
reg = string({arcs.regime});
cells = picard_methods(["least-squares MCPI" "CGL/CC" "LGL/Cheb" "MGPI0.5" "interpolating MCPI"]);
switch mode
    case 'smoke'
        idx = [find(reg == "HEO" & [arcs.nrev] == 0, 1), find(reg == "hard" & [arcs.nrev] == 0, 1)];
        Ns = [8 9 16 17];
        out = 'test2_arcs_smoke';
    case 'full'
        rs = RandStream('mlfg6331_64', 'Seed', 2027);
        idx = [];
        for p = {"HEO", 20; "hard", 20; "LEO", 4; "MEO", 3; "GEO", 3}'
            m = find(reg == p{1});
            idx = [idx, m(randperm(rs, numel(m), p{2}))]; %#ok<AGROW>
        end
        Ns = 6:32;
        out = 'test2_arcs';
    otherwise
        error('run_test2_arcs: mode ''smoke'' or ''full''');
end
if reference_study() == "v2", out = [out '_refv2']; end   % reference v2 rerun (2026-12-12)
t = tic;
run_reference_started(out, idx, cells, [4 8 16 32], Ns, struct('floor_km', 3e-8, 'onestep', true));
fprintf('run_test2_arcs(%s): %d arcs in %.0f s\n', mode, numel(idx), toc(t));
end
