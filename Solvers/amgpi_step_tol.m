function tol = amgpi_step_tol(rule, n_steps, tau_left)
%AMGPI_STEP_TOL  Per-step tolerance derived from the arc tolerance (plan v3, Test 7,
% decided 2026-12-07; growth law fitted by test7_growth on calibration arcs).
%
%   tol = amgpi_step_tol(rule, n_steps, tau_left)
%
% rule      struct: tol_arc (km, the tolerance on the end point of the whole arc),
%           law ("linear" | "rw"), c, beta (from test7_growth)
% n_steps   number of steps of the arc
% tau_left  orbits from the end of the step to the end of the arc (t_end - t_k)/T
%
% A step error e_k is assumed to reach the arc end as e_k (1 + beta tau_left). The
% arc tolerance is shared equally:
%   linear (errors add in one direction):  tol_k = tol_arc / (c n_steps (1 + beta tau))
%   rw     (errors partly cancel):          tol_k = tol_arc / (c sqrt(n_steps) (1 + beta tau))
switch string(rule.law)
    case "linear", m = n_steps;
    case "rw",     m = sqrt(n_steps);
    otherwise, error('amgpi_step_tol: unknown law "%s"', rule.law);
end
tol = rule.tol_arc ./ (rule.c * m * (1 + rule.beta * tau_left));
end
