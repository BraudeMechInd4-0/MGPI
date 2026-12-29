function stp = mgpi_setup(Nnodes, alpha, opts)
%MGPI_SETUP  Node/basis setup of odeMPGI and odeMPGIrev, computed once.
%
%   stp = mgpi_setup(Nnodes, alpha)
%   stp = mgpi_setup(Nnodes, alpha, opts)
%
% Everything here depends only on the number of nodes (options.N), the Gegenbauer
% parameter(s) and the node count, not on the segment, the state or the direction of
% integration, so it can be computed once and reused by every integrator call:
%
%   options.mgpi = mgpi_setup(options.N, options.alpha);
%
% odeMPGI/odeMPGIrev use options.mgpi when it was built for the same settings, and
% compute the same thing themselves otherwise.
%
% Optional opts (Paper 2 study; the defaults reproduce the single-alpha setup
% bit for bit):
%   opts.alpha_nodes - alpha that places the nodes and quadrature weights
%                      (0 = CGL, otherwise Gegenbauer-Gauss-Lobatto). Default: alpha
%   opts.alpha_basis - alpha of the polynomial basis: fit, integration matrix S,
%                      boundary rows and dense output. Default: alpha
%   opts.M           - number of nodes per segment. The degree is still set by
%                      Nnodes (degree Nnodes-1); M > Nnodes oversamples the
%                      least-squares fit. Default: Nnodes. M = Nnodes-1 is the
%                      square fit: one coefficient per node, i.e. interpolation
%                      (the weights then play no role). On CGL nodes that is Bai &
%                      Junkins's MCPI (Clenshaw-Curtis collocation); on LGL nodes it
%                      is Lobatto IIIA. In odeMPGI: options.N = M+1, options.M = M.
%   opts.weights     - least-squares weights at the nodes:
%                      'matched' (default): the nodes' own Gauss-Lobatto weights
%                        (CGL: Chebyshev measure; GGL: (1-tau^2)^(alpha_nodes-1/2))
%                      'interp': interpolatory weights on the given nodes for the
%                        measure (1-tau^2)^(beta-1/2), exact for degree <= M-1
%                        (moment equations in the Chebyshev basis). beta = 1/2 is
%                        measure 1 (on CGL nodes: Clenshaw-Curtis); beta = 0 is the
%                        Chebyshev measure.
%                      'cc': same as 'interp' with beta = 1/2.
%   opts.beta        - measure exponent for 'interp' (required there)
%   opts.top_scale   - factor on the top fit coefficient (default 1). With the square
%                      fit on CGL nodes, top_scale = 2 is Bai & Junkins's MCPI as
%                      their eq. 6 reads (series with only the first term halved),
%                      which is not exact interpolation (that halves the last term
%                      too). Mechanism study, 2026-12-03.
%
% Fields:
%   Nnodes, alpha       - what it was built for (alpha = alpha_basis)
%   alpha_nodes, alpha_basis, Mnodes
%   tau                 - nodes on [-1, 1] (row, Mnodes points)
%   A                   - weighted least-squares operator, degree N-1 basis  (N x Mnodes)
%   C                   - degree-N basis evaluated at the nodes               (Mnodes x N+1)
%   P_fwd, P_bwd        - integration operators (I - L) * S, with the boundary row of L
%                         at tau = -1 (forward, odeMPGI) or tau = +1 (backward,
%                         odeMPGIrev)
%   coeffs, powers      - degree-N Gegenbauer coefficients for dense output
%                         ([] if alpha_basis = 0)
%   weights, beta, w    - weight rule, its measure exponent (NaN for 'matched') and
%                         the node weights used (column; any positive scale)
%   w_min               - smallest weight (interpolatory weights can be negative)

if nargin < 3 || isempty(opts)
    opts = struct();
end
alpha_nodes = alpha;
alpha_basis = alpha;
Mnodes      = Nnodes;
if isfield(opts, 'alpha_nodes') && ~isempty(opts.alpha_nodes), alpha_nodes = opts.alpha_nodes; end
if isfield(opts, 'alpha_basis') && ~isempty(opts.alpha_basis), alpha_basis = opts.alpha_basis; end
if isfield(opts, 'M')           && ~isempty(opts.M),           Mnodes      = opts.M;           end
weights = 'matched';  beta = NaN;
if isfield(opts, 'weights') && ~isempty(opts.weights), weights = char(opts.weights); end   % (no lower(): 'lower' is a variable below)
if strcmp(weights, 'cc'), weights = 'interp'; beta = 0.5; end
if isfield(opts, 'beta') && ~isempty(opts.beta), beta = opts.beta; end
top_scale = 1;
if isfield(opts, 'top_scale') && ~isempty(opts.top_scale), top_scale = opts.top_scale; end
if ~ismember(weights, {'matched', 'interp'})
    error('mgpi_setup: unknown weights ''%s''', weights);
end
if strcmp(weights, 'interp') && isnan(beta)
    error('mgpi_setup: weights ''interp'' needs opts.beta');
end
if strcmp(weights, 'matched'), beta = NaN; end
if Mnodes < Nnodes - 1
    error('mgpi_setup: M (%d) must be >= N-1 (%d); fewer nodes than fit coefficients is underdetermined', Mnodes, Nnodes - 1);
end

N  = Nnodes - 1;   % degree, as in the integrators: N+1 coefficients, 0..N
Mi = Mnodes - 1;   % node index range 0..Mi

%% Nodes and quadrature weights (alpha_nodes)
if alpha_nodes == 0
    tau = fliplr(cos((0:Mi)*(pi/Mi))); %Gauss lobato nodes
    w  = ones(length(tau),1);
    w(1) = 0.5;
    w(end) = 0.5;
else
    ab  = r_jacobi(Mi+2, alpha_nodes-0.5, alpha_nodes-0.5);
    xw  = globatto(Mi-1, ab, 1, -1, 1);
    [tau,idx] = sort(xw(:,1));
    tau = tau';
    w = xw(idx,2);
end
if strcmp(weights, 'interp')
    w = interp_weights(tau, beta);
end

%% Fit basis (degree N-1) and integration matrix S (alpha_basis)
if alpha_basis == 0
    C = cos((0:N-1)'*acos(tau))'; %eq A6 k = 0,1,2,...N-1
    s_ = 1./(4:2:2*N);
    S_3 = zeros(N+1);
    S_3(2:end,2:end) = diag([-.5,-s_(1:end-1)],1);
    S_2 = diag([1,s_],-1);
    S_1 = S_2+S_3;
    S = S_1(:,1:N);
    S(1,:) = [1/4, zeros(1,N-1)];
else
    [coeffs,powers] = gegenbauer_precompute(N-1, alpha_basis);
    C = gegenbauer_eval(coeffs, powers, tau);

    k1 = 0:N-1;
    lower = 1./(2*(k1+alpha_basis));

    k2 = 0:N-2;
    upper = -1./(2*(k2+1+alpha_basis));

    S = zeros(N+1, N);
    S(2:N+1, 1:N) = S(2:N+1, 1:N) + diag(lower);   % sub-diagonal: row k+1, col k
    S(1:N-1, 2:N) = S(1:N-1, 2:N) + diag(upper);   % super-diagonal: row k, col k+1
    S(1,1) = 1;                                      % special: integral of C_0 contributes to C_0 row
end

W = diag(w);

A = (C'*W*C)\C'*W;
if top_scale ~= 1
    A(end, :) = top_scale * A(end, :);   % scale the top fit coefficient (see opts.top_scale)
end

%% Degree-N basis at the nodes, for x = C*b (alpha_basis)
if alpha_basis == 0
    C = cos((0:N)'*acos(tau))';
    coeffs = [];
    powers = [];
else
    [coeffs,powers] = gegenbauer_precompute(N, alpha_basis);
    C = gegenbauer_eval(coeffs, powers, tau);
end

% Lobatto node sets (CGL and GGL) include both endpoints, so the first and last rows
% of C are the basis at tau = -1 and tau = +1.
Cm1 = C(1,:);     % basis at tau = -1 (forward)
Cp1 = C(end,:);   % basis at tau = +1 (backward)

stp = struct('Nnodes', Nnodes, 'alpha', alpha_basis, ...
             'alpha_nodes', alpha_nodes, 'alpha_basis', alpha_basis, 'Mnodes', Mnodes, ...
             'tau', tau, 'A', A, 'C', C, ...
             'P_fwd', (eye(N+1) - [Cm1;zeros(N,N+1)]) * S, ...
             'P_bwd', (eye(N+1) - [Cp1;zeros(N,N+1)]) * S);
% Assigned separately: coeffs/powers may be cell arrays, which struct() would expand
% into a struct array.
stp.coeffs = coeffs;
stp.powers = powers;
stp.weights = weights;
stp.beta    = beta;
stp.top_scale = top_scale;
stp.w       = w(:);
stp.w_min   = min(w);
end

function w = interp_weights(tau, beta)
% Interpolatory quadrature weights on the nodes tau for the measure
% (1-t^2)^(beta-1/2) on [-1, 1]: sum_j w_j p(tau_j) = integral of p times the
% measure, for every polynomial p of degree <= numel(tau)-1. Moment equations in
% the Chebyshev basis (well conditioned on Lobatto-type nodes); the moments come
% from a Gauss-Jacobi rule with exponents beta-1/2, exact at this degree.
M = numel(tau);
V = cos((0:M-1)' * acos(tau(:)'));                 % T_k(tau_j), M x M
K = M + 2;
ab = r_jacobi(K, beta - 0.5, beta - 0.5);
xw = gauss(K, ab);                                  % exact to degree 2K-1
mu = cos((0:M-1)' * acos(xw(:, 1)')) * xw(:, 2);    % int T_k(t) (1-t^2)^(beta-1/2) dt
w = V \ mu;
end
