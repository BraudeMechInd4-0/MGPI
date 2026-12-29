function c = amgpi_configs(cellname, Nmin, rule, varargin)
%AMGPI_CONFIGS  The full adaptive method of plan v3, section 4 ("Adaptive MGPI: the
% full method", decided 2026-12-07), for one method (study cell) and one N ladder.
%
%   c = amgpi_configs(cellname, Nmin, rule)
%   c = amgpi_configs(cellname, Nmin, rule, 'name', value, ...)   override any field
%
% cellname  "MGPI0.5" | "least-squares MCPI" | "interpolating MCPI"
% Nmin      lowest N; the ladder is Nmin * [1 2 4], each step starting at 2 Nmin
% rule      per-step tolerance rule (amgpi_step_tol: tol_arc, law, c, beta), or []
%           for the fixed per-step tolerance c.tol (3e-8 km) and Picard AbsTol 1e-9
%
% The method: settled-iterate check (correction 1e-4 km); a_pert tail flags; a
% flagged step with a jump (gap test) is cut at the bisected switch with a bridge
% ("bisect_cut"), otherwise split into 4 pieces (maximum depth 2); an unflagged step
% passes the endpoint criterion (raise N on failure, hand N/2 to the next step when
% the predicted error at N/2 passes); carry-forward of split patterns. Picard
% stopping tolerance = tol_k * abstol_frac (0.1). refine = true: the switch is located
% again from the clean state left of it and cut there (march_arc, cut_refined; added
% 2026-12-07 after the bridge's velocity error was found). tf = true: the tuning-free
% method (march_arc; plan v3, Test 7, "Tuning-free detection and N control"); defect,
% gap_cut, gap_Nmin, vel, growth (along-track drift, 2026-12-08) are its settings; track (2026-12-08): kink-window tracking (march_arc, kw_build). cal_key: calibration for march_set (several per cell).
c = struct('name', "", 'cell', string(cellname), 'alpha', NaN, 'N0', 2 * Nmin, 'detect', true, ...
    'pieces', 4, 'maxdepth', 2, 'first', "split", 'carry', true, 'timing', "settled", 'snap_level', 1e-4, ...
    'snap_levels', [1e-2 1e-4 1e-6], 'nctl', "end", 'Nset', Nmin * [1 2 4], 'tol', 3e-8, 'eps_apc', 1e-13, ...
    'AbsTol', 1e-9, 'maxIter', 2000, 'deltas', [4 8 16 32], 'kick', "bisect_cut", 'tol_rule', rule, ...
    'abstol_frac', 0.1, 'diag', true, 'refine', true, 'refine_width', 1e-9, ...
    'tf', false, 'defect', false, 'vel', true, 'growth', true, 'wstop', true, 'carryN', false, 'track', false, 'kinkcut', "", 'kinklimit', "depth", 'kinkwin', false, 'raiseN', true, 'lowerN', true, 'cause', true, 'gaptest', true, 'rhofb', true, 'gap_cut', 1, 'gap_Nmin', 12, 'cal_key', "");
cm = picard_methods(cellname).mopts;  c.alpha = cm.alpha;
switch string(cellname)
    case "MGPI0.5",            tg = "MGPI";
    case "least-squares MCPI", tg = "lsMCPI";
    case "interpolating MCPI", tg = "intMCPI";
end
c.name = sprintf("%s_Nmin%d", tg, Nmin);
if ~isempty(rule), c.name = c.name + sprintf("_tol%.0e", rule.tol_arc); end
for k = 1:2:numel(varargin), c.(varargin{k}) = varargin{k + 1}; end
end
