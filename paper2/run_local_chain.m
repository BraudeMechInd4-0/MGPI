function run_local_chain(modes, variant, tag)
%RUN_LOCAL_CHAIN  run_local, analyze_local and ledger_local for each mode in turn.
% Checks and the ledger only report; nothing stops on them (user, 2026-12-18). A run that
% throws or ends non-finite is caught and logged by march_set; the set goes on. The only
% stop: more than 10% of a mode's runs end in a caught error (chain_error_rate) -> stop
% after that mode and report. A mode whose run_local or analysis throws is logged and the
% chain goes on with the next mode.
%
%   run_local_chain({'long14', 'main', 'ablation', 'burn'}, 'full')
%   run_local_chain(modes, 'smoke', '_1218')     tag: folder suffix (run_local)
if nargin < 2, variant = 'full'; end
if nargin < 3, tag = ''; end
for i = 1:numel(modes)
    t0 = tic;
    fprintf('%s  chain: %s (%s) start\n', char(datetime('now')), modes{i}, variant);
    try
        out = run_local(modes{i}, variant, tag);
    catch me
        fprintf('%s  chain: %s FAILED in run_local (chain goes on): %s\n', char(datetime('now')), modes{i}, me.message);
        continue
    end
    [~, folder] = fileparts(out);
    try
        analyze_local(folder);
    catch me
        fprintf('%s  chain: %s analysis failed (chain goes on): %s\n', char(datetime('now')), modes{i}, me.message);
    end
    try
        ledger_local(folder);
    catch me
        fprintf('%s  chain: %s ledger failed (chain goes on): %s\n', char(datetime('now')), modes{i}, me.message);
    end
    [stop, ne, nr, nn] = chain_error_rate(out);
    fprintf('%s  chain: %s done in %.1f h: %d runs, %d caught errors (%.1f%%), %d ended non-converged\n', ...
        char(datetime('now')), modes{i}, toc(t0) / 3600, nr, ne, 100 * ne / max(nr, 1), nn);
    if stop
        fprintf('%s  chain: STOPPED after %s: more than 10%% of its runs ended in a caught error\n', ...
            char(datetime('now')), modes{i});
        return
    end
end
fprintf('%s  chain: all done\n', char(datetime('now')));
end
