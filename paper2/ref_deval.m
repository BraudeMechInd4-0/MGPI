function X = ref_deval(sol, t, idx)
%REF_DEVAL  Evaluate the study reference at times t (drop-in for deval).
%
%   X = ref_deval(sol, t)          X is 6 x numel(t), like deval
%   X = ref_deval(sol, t, idx)     components idx only
%
% sol is either a piecewise reference from reference_arc (struct with field
% 'pieces': each piece integrated in its own shifted time starting at sol.t0(k))
% or an ordinary ode solution structure, which is passed to deval.
% Encke references (reference_arc_encke, sol.kind = "encke"): each piece holds the
% deviation from the Kepler orbit of sol.x0(:, k); the state is their sum.

if ~isfield(sol, 'pieces')
    if nargin < 3, X = deval(sol, t); else, X = deval(sol, t, idx); end
    return
end
if nargin < 3, idx = 1:6; end
t = t(:)';
X = zeros(numel(idx), numel(t));
k = discretize(t, [sol.t0(:); Inf]');           % piece containing each t
k(t < sol.t0(1)) = 1;                           % guard tiny negative roundoff
for p = unique(k(~isnan(k)))
    m = k == p;
    len = sol.t1(p) - sol.t0(p);
    tl = min(max(t(m) - sol.t0(p), 0), len);    % local time, clamped to the piece
    if isfield(sol, 'kind') && sol.kind == "encke"           % Kepler orbit + deviation (reference v2)
        Xm = kepler_prop(sol.x0(:, p), sol.mu, tl) + deval(sol.pieces{p}, tl);
        X(:, m) = Xm(idx, :);
    else
        X(:, m) = deval(sol.pieces{p}, tl, idx);
    end
end
end
