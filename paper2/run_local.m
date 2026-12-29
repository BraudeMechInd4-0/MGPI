function out = run_local(mode, variant, tag)
%RUN_LOCAL  The runs in the local tolerance mode (cfg.tolmode "local", decided
% 2026-12-17, user). RelTol is the only knob: AbsTol_r = 1e-12 km, AbsTol_v =
% 1e-15 km/s. Scored as error vs cost (analyze_local), no "met".
%
%   out = run_local(mode, variant)    variant 'full' or 'smoke'
%   out = run_local(mode, variant, tag)  output folder local_<mode>[_smoke]<tag>
%
% mode 'long30'   the 8 LEO arcs of 30 days (arcs_long30.mat, long30_arcs), 3 workers
%                 (memory: about 4.5 GB per arc for the reference and its check)
%      'long14'   the 40 arcs of 14 days, 8 per regime (arcs_long14.mat,
%                 arc_suite; decided 2026-12-17, user), 3 workers
%      'main'     the 300 held-out arcs of the main comparison (arc_level_sets.held) plus
%                 50 natural arcs each LEO, MEO, GEO (suite_1217_natural.mat main_nat)
%      'ablation' the 100 calibration thrust arcs (arc_level_sets cal32_idx) plus 20
%                 natural arcs per regime (suite_1217_natural.mat abl_nat)
%      'burn'     the 900 burn-sweep arcs (burn_sweep_refv2/sweep_arcs.mat)
% Methods (delta 8 and 16):
%   adaptive  AMGPI, AlsMCPI, AintMCPI (amgpi_local) at RelTol 1e-8 .. 1e-12
%   fixed N   <cell>_fixed<N>, N in {12 16 24 32 48}, delta 8, 16, 32, local Picard
%             stop, no sectioning: RelTol 1e-9 and 1e-12 (main), 1e-12 (long30);
%             burn: N = 16 only, delta 8 and 16, RelTol 1e-9 and 1e-12
%   ablation  run_ablation's configurations on the local AMGPI, RelTol 1e-9 and
%             1e-12, without _noVel, _noDrift and _noWstop (they switch the arc-end
%             weights, not used in the local mode; dropped 2026-12-17, user)
% Reference (march_set, 2026-12-18): every run scored against refv2 at T/9216; the
% check |T/4608 - T/9216| at every orbit end and the arc end, on all modes (burn too).
% Smoke variants: long30 2 arcs cut to 1 day; long14 per regime the hardest natural
% and one random thrust arc, cut to 1 day (10 arcs); main 1 arc per family (nrev 5
% where the family has one, else the first with nrev <= 5); ablation 2 thrust arcs
% (nrev 0 and 5) and the natural hard arc with the most orbits; burn 4 arcs. All configurations as full.
% -> paper2/results/local_<mode>[_smoke]/ (march_set: per-arc files, resumes,
%    never overwrites).
root = paper2_paths();
rels = [1e-8 1e-9 1e-10 1e-11 1e-12];
cells = ["MGPI0.5" "least-squares MCPI" "interpolating MCPI"];
A = [];
nw = 4;  refcheck = true;
switch mode
    case 'long30'
        L = load(fullfile(root, 'paper2', 'results', 'arcs_long30.mat'), 'arcs');  arcs = L.arcs;
        if strcmp(variant, 'smoke')
            fam = string({arcs.family});
            arcs = arcs([find(fam == "long_natural", 1), find(fam == "long_thrust", 1)]);
            for i = 1:numel(arcs), arcs(i).tm = 86400;  arcs(i).nrev = floor(86400 / arcs(i).T_orb); end
        end
        cfgs = [adaptive(cells, rels), fixed(cells, [12 16 24 32 48], 1e-12, [8 16 32])];
        nw = 3;
        groups = {arcs};
    case 'long14'
        L = load(fullfile(root, 'paper2', 'results', 'arcs_long14.mat'), 'arcs');  arcs = L.arcs;
        if strcmp(variant, 'smoke')
            rg = string({arcs.regime});  fam = string({arcs.family});  pick = [];
            for r = unique(rg, 'stable')
                pick = [pick, find(rg == r & fam == "long_natural" & [arcs.hardness_q] == 7, 1), ...
                    find(rg == r & fam == "long_thrust" & ~[arcs.twin], 1)]; %#ok<AGROW>
            end
            arcs = arcs(pick);
            for i = 1:numel(arcs), arcs(i).tm = 86400;  arcs(i).nrev = floor(86400 / arcs(i).T_orb); end
        end
        cfgs = [adaptive(cells, rels), fixed(cells, [12 16 24 32 48], 1e-12, [8 16 32])];
        nw = 3;
        groups = {arcs};
    case 'main'
        A = arc_level_sets();
        Nn = load(fullfile(root, 'paper2', 'results', 'suite_1217_natural.mat'), 'main_nat');
        held = [A.held, Nn.main_nat];
        fam = cellfun(@(a) string(a.family), held);
        if strcmp(variant, 'smoke')
            nv = cellfun(@(a) a.nrev, held);  pick = [];
            for f = unique(fam)
                i = find(fam == f & nv == 5, 1);  if isempty(i), i = find(fam == f & nv <= 5, 1); end
                pick = [pick, i]; %#ok<AGROW>
            end
            held = held(pick);  fam = fam(pick);
        end
        cfgs = [adaptive(cells, rels), fixed(cells, [12 16 24 32 48], [1e-9 1e-12], [8 16 32])];
        groups = {};
        for f = unique(fam), groups{end + 1} = [held{fam == f}]; end %#ok<AGROW>
    case 'ablation'
        A = arc_level_sets();
        Tt = load(fullfile(root, 'paper2', 'results', 'arcs_thrust.mat'), 'arcs');  Tt = Tt.arcs;
        arcs = Tt(A.cal32_idx);
        if strcmp(variant, 'smoke')
            nv = [arcs.nrev];  arcs = arcs([find(nv == 0, 1), find(nv == 5, 1)]);
        end
        for i = 1:numel(arcs), arcs(i).family = "thrust"; end
        Nn = load(fullfile(root, 'paper2', 'results', 'suite_1217_natural.mat'), 'abl_nat');
        nat = [Nn.abl_nat{:}];
        if strcmp(variant, 'smoke')
            hr = string({nat.regime}) == "hard";  [~, j] = max([nat.nrev] .* hr);   % the hard arc with the most orbits
            nat = nat(j);
        end
        cfgs = [ablation(1e-9), ablation(1e-12)];
        groups = {arcs, nat};
    case 'burn'
        W = load(fullfile(root, 'paper2', 'results', 'burn_sweep_refv2', 'sweep_arcs.mat'), 'W');  W = W.W;
        S = load(fullfile(root, 'paper2', 'results', 'arcs.mat'), 'arcs');  S = S.arcs;
        if strcmp(variant, 'smoke'), W = W([1 2 451 452], :); end
        arcs = cell(1, height(W));
        for i = 1:height(W)
            a = S([S.id] == W.base_id(i));
            a.family = "burn";  a.burn_acc = 1e-7;  a.base_id = a.id;  a.id = W.arc_id(i);  a.burns = W.burns{i};
            arcs{i} = a;
        end
        arcs = [arcs{:}];
        cfgs = [adaptive(cells, rels), fixed(cells, 16, [1e-9 1e-12], [8 16])];
        groups = {arcs};
    otherwise
        error('run_local: mode is long14, long30, main, ablation or burn');
end
name = ['local_' mode];  if strcmp(variant, 'smoke'), name = [name '_smoke']; end
if nargin >= 3 && ~isempty(tag), name = [name char(tag)]; end
out = fullfile(root, 'paper2', 'results', name);
cals = containers.Map();  cals('none') = struct();
p = gcp('nocreate');
if ~isempty(p) && p.NumWorkers ~= nw, delete(p); p = []; end
if isempty(p), parpool('Processes', nw); end
fprintf('%s  run_local(%s, %s): %d arc groups, %d configurations, %d workers -> %s\n', char(datetime('now')), ...
    mode, variant, numel(groups), numel(cfgs), nw, out);
for g = 1:numel(groups)                         % one call per family (uniform fields)
    march_set(groups{g}, cfgs, cals, out, char(string(groups{g}(1).family)), [], refcheck);
end
end

function lt = loc(rel)
lt = struct('RelTol', rel, 'AbsTol_r', 1e-12, 'AbsTol_v', 1e-15);
end

function cfgs = adaptive(cells, rels)
cfgs = [];
for rel = rels
    for cl = cells
        c = amgpi_local(loc(rel), cl, 12);  c.deltas = [8 16];
        cfgs = addc(cfgs, c);
    end
end
end

function cfgs = fixed(cells, Ns, rels, deltas)
cfgs = [];
for rel = rels
    for cl = cells
        for N = Ns
            c = amgpi_local(loc(rel), cl, N / 2);   % N0 = 2 N_min = N, never changed
            c = fixN(c);
            c.name = replace(extractAfter(c.name, 1), sprintf("_Nmin%d", N / 2), sprintf("_fixed%d", N));
            c.deltas = deltas;
            cfgs = addc(cfgs, c);
        end
    end
end
end

function cfgs = ablation(rel)
% run_ablation's configurations on the local AMGPI (names as run_ablation's tags)
M = amgpi_local(loc(rel));
cfgs = [];
add(M, "_full");
c = M;  c.maxdepth = 0;                          add(c, "_noS");
c = M;  c.raiseN = false;                        add(c, "_noR");
c = M;  c.lowerN = false;                        add(c, "_noL");
c = M;  c.cause = false;                         add(c, "_noC");
c = M;  c.gaptest = false;                       add(c, "_noK");
c = M;  c.kinkcut = "";  c.kinklimit = "depth";  add(c, "_halve");
c = M;  c.carryN = false;                        add(c, "_noCarryN");
c = M;  c.track = false;  c.carry = true;        add(c, "_tree");
c = M;  c.track = false;  c.carry = false;       add(c, "_noPattern");
c = M;  c.rhofb = false;                         add(c, "_noRho");
c = M;  c.timing = "conv";                       add(c, "_conv");
c = amgpi_local(loc(rel), "MGPI0.5", 8);  c.name = M.name;  add(c, "_Nmin8");
b1 = fixN(M);                                     add(b1, "_B1");
b2 = b1;  b2.maxdepth = 8;                        add(b2, "_B2");
b3 = b2;  b3.raiseN = true;  b3.lowerN = true;    add(b3, "_B3");
b4 = b3;  b4.gaptest = true;  b4.kinkcut = "B";  b4.kinklimit = "length";  add(b4, "_B4");
b5 = b4;  b5.carryN = true;                       add(b5, "_B5");
f16 = fixN(amgpi_local(loc(rel), "MGPI0.5", 8));                 % plain MGPI at N = 16, nothing adaptive
f16.name = "MGPI_fixedN16" + sprintf("_loc%.0e", rel);  add(f16, "_fixed16");   % name fixed (2026-12-18, user)
    function add(c, tag)
        c.name = c.name + tag;  c.deltas = [8 16];
        cfgs = addc(cfgs, c);
    end
end

function c = fixN(c)
% fixed N = N0 (= 2 N_min): no sectioning, no N change, no gap test, nothing carried
% (as run_main / run_ablation); the local test is still logged, the local Picard stop used
c.maxdepth = 0;  c.raiseN = false;  c.lowerN = false;  c.gaptest = false;
c.kinkcut = "";  c.kinklimit = "depth";  c.carryN = false;  c.track = false;  c.carry = false;
end

function cfgs = addc(cfgs, c)
if isempty(cfgs), cfgs = c; else, cfgs(end + 1) = c; end
end
