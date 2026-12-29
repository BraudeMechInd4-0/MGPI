function [X1, tn, F] = picard_one_step(f, stp, ts, te, exact, x0)
%PICARD_ONE_STEP  One Picard step of odeMPGI started from the exact solution at the
% nodes (plan v3, section 3.4: isolates the endpoint quadrature from the coupling).
%
%   [X1, tn, F] = picard_one_step(f, stp, ts, te, exact, x0)
%
% f      force, f(t, X) with t a column of times and X one state per row (odeMPGI form)
% stp    setup from mgpi_setup (nodes, weights, basis of the cell)
% ts,te  segment; nodes at tn = om2 * tau + om1, om2 = (te - ts)/2, om1 = (te + ts)/2
% exact  function returning the exact states (rows) at a column of times
% x0     start state (row); normally exact(ts)
% X1     the states after one step at the nodes (rows; last row = the end of the
%        segment, tau = +1), computed exactly as one pass of odeMPGI's loop:
%          F = f(tn, exact(tn));  bi = [x0; 0] + om2 * P_fwd * A * F;  X1 = C * bi
% With the exact states in F, the error of X1 is the error of the fit-and-integrate
% step alone: at the end of the segment it is the quadrature error of the cell's
% endpoint rule applied to the exact integrand (measure-1 weights: the identity).
% Comparing it with the converged iteration shows how much comes through the
% Picard coupling (the interior).
tau = stp.tau(:);
om2 = (te - ts) / 2;  om1 = (te + ts) / 2;
tn = om2 * tau + om1;
Xn = exact(tn);
F = f(tn, Xn);
d = size(F, 2);
N = size(stp.P_fwd, 1) - 1;                       % degree (C has N+1 columns)
bi = [x0(:)'; zeros(N, d)] + om2 * stp.P_fwd * stp.A * F;
X1 = stp.C * bi;
end
