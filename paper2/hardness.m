function H = hardness(f, sol, ts, te, Nlist, n_check)
%HARDNESS  Segment hardness H_s(N) (Junkins/Atallah form).
%
%   H = hardness(f, sol, ts, te, Nlist)
%   H = hardness(f, sol, ts, te, Nlist, n_check)
%
% For each N in Nlist: interpolate the total reference acceleration a(t) =
% f(t, x_ref(t))(4:6) at N CGL points on [ts, te] with a degree N-1 Chebyshev
% polynomial, and compare with a(t) at n_check (default 100) equidistant points:
%
%   H(N) = max_k ||a_fit(t_k) - a(t_k)|| / max_k ||a(t_k)||.
%
% It depends only on the reference, the segment and N -- the same in every arm.
% f may also be a handle of t alone returning the 3xn acceleration (for tests);
% then sol is ignored.

if nargin < 6 || isempty(n_check), n_check = 100; end
H = zeros(size(Nlist));
tauc = linspace(-1, 1, n_check);
a_true = accel(f, sol, ts + (tauc + 1) * (te - ts) / 2);   % 3 x n_check
scale = max(vecnorm(a_true, 2, 1));
for k = 1:numel(Nlist)
    N = Nlist(k);
    tau = cos((N-1:-1:0) * pi / (N-1));                    % CGL, -1 -> 1
    a_n = accel(f, sol, ts + (tau + 1) * (te - ts) / 2);   % 3 x N
    T   = cos((0:N-1)' * acos(tau))';                      % N x N
    cf  = T \ a_n';                                        % N x 3
    Tc  = cos((0:N-1)' * acos(tauc))';                     % n_check x N
    a_fit = (Tc * cf)';
    H(k) = max(vecnorm(a_fit - a_true, 2, 1)) / scale;
end
end

function a = accel(f, sol, t)
if isempty(sol)
    a = f(t);
    return
end
% States go in as rows (n x 6), as odeMPGI passes them: the force model's 6 x n
% column branch is only valid for n = 1 (ode78). n = 6 would be ambiguous, so
% that case is split in two calls.
x = ref_deval(sol, t)';        % n x 6
if size(x, 1) == 6
    a = [accel(f, sol, t(1:3)), accel(f, sol, t(4:6))];
    return
end
dx = f(t, x);              % n x 6
a  = dx(:, 4:6)';
end
