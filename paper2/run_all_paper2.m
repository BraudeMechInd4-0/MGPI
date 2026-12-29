function run_all_paper2(parts)
%RUN_ALL_PAPER2  Run every test of Paper 2 and make all its CSVs,
% tables and figures, in dependency order.
%
%   run_all_paper2()            all parts, in the order below
%   run_all_paper2("thrust")    one part; or a list, e.g. ["test2" "thrust"]
%
% Parts (approximate run times on 4 workers, from the logs of the original runs):
%   arcs      arc sets: arcs.mat, arcs_thrust.mat, test6_arcs.mat            (~20 min)
%   test0     Test 0: reference-started segments of 2,500 natural arcs, three
%             methods, and its tables (censored ratios, parity, band-edge
%             crossings, slow contraction)                                    (~50 h)
%   arcs2     arc sets that need Test 0: arc hardness, the arc-level test
%             suite, the burn-sweep arcs                                      (~5 min)
%   test1     Test 1 tables (where MCPI is hard), from the Test 0 rows        (~15 min)
%   test2     Test 2: synthetic problems (with Bai's MCPI variant), one Picard
%             step, alpha-fine grid, real arcs, and their tables             (~11 h + Bai)
%   thrust    thrust run: reference-started segments of 500 continuous-thrust
%             arcs, three methods in one run, and its analyses: silent failure,
%             detection, error bounds, jump-test cut-off, kink gap location,
%             end-error tables                                                (~12 h + tables)
%   refcheck  per-segment self-check of the reference, derived-result check   (~25 min)
%   weekend   the arc-level runs of the adaptive propagator with the local
%             tolerance (14-day arcs, main comparison, ablation, burn sweep),
%             with their tables and ledgers                                  (~35 h)
%   analysis  arc-level result tables (Part II and III), ablation cut
%             variants, burn catch thresholds                                 (~1 h)
%   paper     every figure and table of the paper, from the outputs above
%             (paper2/results/paper/{figures,tables}, with manifest.csv /
%             manifest.md listing each file's source and rule)               (~20 min)
%
% Floor: 1e-8 km wherever a physical floor is used (the per-segment analyses write to
% folders with the suffix _floor1e8). The synthetic Test 2 problems keep their
% machine-precision floor 1e-13; whole arcs are scored against their own reference
% (at the reference: arc-end error <= 10 x the difference of the T/4608 and T/9216
% references). The reference is v2 (Encke, piecewise in shifted time) throughout;
% the environment variable MGPI_REFERENCE must be unset.
%
% Outputs go to paper2/results/. Nothing is overwritten:
% the run steps resume per arc file (arcs already on disk are skipped) and the table and
% figure steps refuse an existing output folder. Every part is logged to
% paper2/results/logs/<part>.log (diary); a few numbers are printed, not
% written to a table (Test 2 alpha = 0.5 check, derived-result check, non-monotone
% adaptive curves). A failed step is logged and the next step runs; search the logs
% for FAILED.
%
% Requires MATLAB with the Parallel Computing and Statistics and Machine Learning
% toolboxes, and the third-party libraries of README.md (OPQ, matlab2tikz, table2latex)
% on the path (setup_matlab_paths).

addpath(fileparts(mfilename('fullpath')));
root = paper2_paths();  cd(root);
all_parts = ["arcs" "test0" "arcs2" "test1" "test2" "thrust" "refcheck" "weekend" "analysis" "paper"];
if nargin < 1 || isempty(parts), parts = all_parts; end
parts = string(parts);
bad = setdiff(parts, all_parts);
if ~isempty(bad), error('run_all_paper2: unknown part(s) %s', strjoin(bad, ', ')); end
assert(reference_study() == "v2", 'run_all_paper2: unset MGPI_REFERENCE (reference v2 is used)');
logs = fullfile(root, 'paper2', 'results', 'logs');
if ~isfolder(logs), mkdir(logs); end
for p = all_parts(ismember(all_parts, parts))
    diary(fullfile(logs, p + ".log"));
    fprintf('\n%s  ==== part %s ====\n', stamp(), p);
    if isempty(gcp('nocreate')), parpool('Processes', 4); end
    run_part(p);
    fprintf('%s  ==== part %s done ====\n', stamp(), p);
    diary off
end
end

function run_part(p)
t0 = 'test0v3_refv2';
LS = "least-squares MCPI";  IN = "interpolating MCPI";  MG = "MGPI0.5";
F1 = 1e-8;  S = '_floor1e8';
pairs3 = {IN, MG; LS, MG; LS, IN};
pairs2 = {LS, MG; IN, MG};
m = fullfile(paper2_paths(), 'paper2');
switch p
    case "arcs"
        step('generate_arcs (arcs.mat, seed 42)', @() generate_arcs());
        step('thrust_arcs (arcs_thrust.mat, seed 7)', @() thrust_arcs());
        step('arc_level_sets (test6_arcs.mat, seed 2029)', @() arc_level_sets());
    case "test0"
        step('Test 0 run', @() run_test0('full'));
        for k = 1:3
            step(sprintf('Test 0 censored, %s vs %s', pairs3{k, :}), @() analyze_test0_censored(t0, F1, pairs3{k, :}, [t0 S]));
        end
        for k = 1:2
            step(sprintf('Test 0 parity, %s vs %s', pairs2{k, :}), @() analyze_test0_parity(t0, F1, pairs2{k, :}, [t0 S]));
            step(sprintf('Test 0 crossings, %s vs %s', pairs2{k, :}), @() analyze_test0_crossings(t0, F1, 200, "all", pairs2{k, :}, true, [t0 S]));
        end
        step('Test 0 slow contraction', @() rho_check_test0(t0, 0.97, F1, [t0 S]));
    case "arcs2"
        step('arc_hardness', @() arc_hardness());
        step('arc_suite', @() arc_suite());
        step('burn_sweep_arcs', @() burn_sweep_arcs());
    case "test1"
        step('Test 1, l.s. MCPI', @() test1_values({t0}));
        step('Test 1, MGPI', @() test1_values({t0}, MG));
        step('Test 1, int. MCPI', @() test1_values({t0}, IN));
    case "test2"
        step('Test 2 synthetic', @() run_test2(test2_grid('full'), 'test2_synth'));
        step('Test 2 synthetic, Bai MCPI', @() run_test2_bai('test2_bai'));
        step('Test 2 one step', @() run_test2_onestep(test2_grid('full'), 'test2_synth_onestep'));
        step('Test 2 alpha-fine grid', @() run_test2(fine_grid(), 'test2_synth_alpha_fine'));
        step('Test 2 synthetic tables', @() analyze_test2('test2_synth', ''));
        step('Test 2 alpha = 0.5 check (printed)', @() run_script(fullfile(m, 'check_continuum_fine.m')));
        step('Test 2 real arcs', @() run_test2_arcs('full'));
        step('Test 2 real-arc tables', @() analyze_test2('', 'test2_arcs_refv2', '', F1, ['test2_arcs_refv2' S]));
    case "thrust"
        % all three methods in one run
        step('thrust run, 500 arcs, three methods', @() run_thrust([], 'thrust_refv2', [LS MG IN]));
        sf = 'silent_failure_thrust_refv2_500_3way';
        for k = 1:3
            step(sprintf('silent failure, %s vs %s', pairs3{k, :}), @() silent_failure_table('thrust_refv2', [sf S], pairs3{k, :}, '', F1));
        end
        step('detection', @() analyze_detect('thrust_refv2', 0.01, F1, ['thrust_refv2' S]));
        step('bound check run', @() check_eps_bounds('run', [], 'thrust_refv2', 'eps_check_refv2_500'));
        step('bound check tables', @() check_eps_bounds('analyze', [], 'thrust_refv2', 'eps_check_refv2_500', F1, ['eps_check_refv2_500' S]));
        step('jump-test cut-off sensitivity', @() gap_cutoff_sensitivity('eps_check_refv2_500', 'refv2_500', 'refv2, 500 thrust arcs'));
        step('kink gap location', @() kink_gap_location('thrust_refv2', 'eps_check_refv2_500', 'refv2_500_cross'));
        ee = 'end_error_3way_thrust_refv2_500';
        step('end-error table', @() end_error_3way_table([ee S], Inf, F1));
        step('end-error table, practical range and matched hardness', @() end_error_3way_matched([ee '_matched' S], Inf, F1, [ee S]));
    case "refcheck"
        step('reference self-check', @() check_reference_self());
        step('derived check (printed)', @() run_script(fullfile(m, 'derived_check.m')));
    case "weekend"
        step('arc-level runs (long14, main, ablation, burn)', @() run_local_chain({'long14', 'main', 'ablation', 'burn'}, 'full'));
    case "analysis"
        step('Part II tables', @() run_script(fullfile(m, 'arc_level_tables.m')));
        step('Part III analysis', @() run_script(fullfile(m, 'arc_level_analysis.m')));
        step('Part III envelopes', @() run_script(fullfile(m, 'arc_level_envelopes.m')));
        step('non-monotone adaptive curves (printed)', @() run_script(fullfile(m, 'rise_check.m')));
        step('ablation cut variants vs full', @() ablation_cut_vs_full());
        step('burn catch thresholds', @() burn_catch_thresholds());
    case "paper"
        step('paper figures and tables', @() make_paper2_outputs());
        step('figure F6 error vs H_s', @() make_f6_error_vs_hs());
end
end

function run_script(f)
% run a script file (some have local functions) in this function's own workspace
run(f);
end

function g = fine_grid()
g = test2_grid('full');
g.continuum = [0.3 0.35 0.4 0.45 0.5 0.55 0.6 0.65 0.7];
end

function step(label, fn)
fprintf('\n%s  ######## %s\n', stamp(), label);
t = tic;
try
    fn();
    fprintf('%s  done: %s (%.0f s)\n', stamp(), label, toc(t));
catch err
    fprintf(2, '%s  FAILED: %s (%.0f s)\n%s\n', stamp(), label, toc(t), getReport(err, 'extended', 'hyperlinks', 'off'));
end
end

function s = stamp(), s = char(datetime('now', 'Format', 'eee HH:mm')); end
