function [tout,xout,errorOutput,model] = odeMPGI(ODEFUN, TSPAN, X0,options)
%[t,x,err] = odeMPGI(ODEFUN, TSPAN,X0)
%[t,x,err] = odeMPGI(ODEFUN, TSPAN,X0,options)
%[tout,xout,errorOutput,model] = odeMPGI(ODEFUN, TSPAN, X0,options)
%Denenberg's [1] MPCI integration method, as described in [2]
% Useage
%       ODEFUN - the function to integrate (the f in the equation dx/dt = f(x,t))
%       TSPAN  - The time span of the integration. Can be [Tstart,Tend] or a
%                vector of timepoints to be evaluated
%       X0     - Initial conditions (shoulve be given as x(t = 0))
%       options.alpha  - The alpha value of the Ultraspherical polynomial
%       options.AbsTol - Absolute tolerance
%       options.RelTol - Relative tolerace
%       options.StopTest - Picard stop test. "mixed" (default): stop when every change
%                 |xnew - xold| <= AbsTol + RelTol*max(|xnew|,|xold|), the usual ODE
%                 solver test. "strict" (used for Paper 1): stop only when every change
%                 <= AbsTol AND every change/(max(|xnew|,|xold|) + RelTol) <= RelTol.
%                 The absolute bound applies to every component, so the iteration
%                 converges much further at the same tolerances, and the remaining
%                 error is that of the basis, not of an early stop. An AbsTol below
%                 the roundoff of the largest state component cannot be met
%                 (maxIter is reached, error -1).
%       options.N     - number of timepoints to be sampled. Optional if TSPAN is a
%                 vector longer than 2, mandatory if it is [Tstart,Tend]
%       options.deltaT - The timestep over each to fit the polynomial.
%       options.alpha_nodes, options.alpha_basis, options.M - optional, for the
%                Paper 2 study: alpha of the nodes/weights, alpha of the basis, and
%                nodes per segment (>= N). Default to alpha, alpha and N. See mgpi_setup.
%       options.xinit - An initial guess. For astrodynamics it is customery to use
%                the solution for the two body problem, or even better one
%                of the SGP analytical methods.
%       tout   - A list of time points
%       xout   - Values of the function approximation on these points
%       error  - error code: 0 if all went well. -1 if failed to converge
%       model - a structure containing the chebychev polynomials.
%       model.ts - a list of timestamps, where each polynomial starts
%       model.b  - a matrix, each line is a set of polynomial coefficients
%                  the first line matches the first time in ts. The first
%                  coefficient is b_0
%                  To compute the function at time t you need sum(T.*b)
%[1] TBD
% See also:
%[2] Bai, X. and Junkins, J.L., 2011. Modified Chebyshev-Picard iteration methods for solution of boundary value problems. The Journal of the astronautical sciences, 58(4), pp.615-642.
%[3] Woollands, R. and Junkins, J.L., 2019. Nonlinear differential equation solvers via adaptive Picard–Chebyshev iteration: Applications in astrodynamics. Journal of Guidance, Control, and Dynamics, 42(5), pp.1007-1022.
%[4]Darin Koblick (2024). Vectorized Picard-Chebyshev Method (https://www.mathworks.com/matlabcentral/fileexchange/36940-vectorized-picard-chebyshev-method), MATLAB Central File Exchange. Retrieved October, 2023. 
%   

%TODO: update the reference        



%% input check and initialization
errorOutput = 0;
if nargin <3
    error("not enough input arguments");
end
if nargin <4
    options = [];
end
if ~isfield(options, 'alpha')
    alpha = 0.5;
else
    alpha = options.alpha;
end
if ~isfield(options, 'AbsTol')
    AbsTol = 1e-12;
else
    AbsTol = options.AbsTol;
end
if ~isfield(options, 'RelTol')
    RelTol = 1e-9;
else
    RelTol = options.RelTol;
end
if ~isfield(options, 'maxIter')
    maxIter = 2000;
else
    maxIter = options.maxIter;
end
if  ~isfield(options, 'N')
    if length(TSPAN) > 2
        N = length(TSPAN);
    else
        N = 32;
    end
else
    N = options.N;
end
if ~isfield(options,'Sec') || isnan(options.Sec) || ~isreal(options.Sec)
    Sec = TSPAN(end);
else
    Sec= options.Sec;
end
if Sec > TSPAN(end)
    Sec = TSPAN(end);
end
% options.StopTest: "mixed" (default) stops the Picard iteration when every change is
% within AbsTol + RelTol*|x|. "strict" (Paper 1) stops only when every change is within
% AbsTol AND every relative change within RelTol; see the header.
strict_stop = false;
if isfield(options, 'StopTest') && ~isempty(options.StopTest)
    switch lower(string(options.StopTest))
        case "mixed",  strict_stop = false;
        case "strict", strict_stop = true;
        otherwise, error('odeMPGI:StopTest', 'options.StopTest must be "mixed" or "strict"');
    end
end
outputmodel = false;
if nargout ==4
    outputmodel = true;
end
% options.trace (needs the model output): store per segment the raw correction
% history max|xnew-xold| per iteration (model.err_hist), the force values at the
% nodes from the last iteration (model.F), the node states of the last two iterates
% (model.X = final, model.Xprev = the iterate F was evaluated at) and the node times
% (model.tn). Recording only; no extra evaluations.
% options.save_pert (with trace; Paper 2 study, 2026-12-03): the force function is
% called with two outputs, [F, Fpert] = ODEFUN(t, X), and the second output (the
% non-gravitational acceleration, one row per node) from the last iteration is kept
% in model.Fpert. Same evaluations as without it; off by default.
trace = outputmodel && isfield(options, 'trace') && ~isempty(options.trace) && options.trace;
save_pert = trace && isfield(options, 'save_pert') && ~isempty(options.save_pert) && options.save_pert;
% options.snap_levels (with save_pert; 2026-12-05): settled-iterate snapshots. For each
% level L (max |xnew - xold| over the nodes), the first iteration whose correction falls
% below L stores the force evaluation of that iteration: model.snaps{k}(j) has fields
% level, iter, Fpert (a_pert at the nodes) and Xeval (the states it was evaluated at).
snap_levels = [];
if save_pert && isfield(options, 'snap_levels'), snap_levels = options.snap_levels(:)'; end
% options.jumps (2026-12-07, Test 6 follow-up): known jumps in the acceleration,
% struct with fields t (k x 1, time in the ODEFUN time frame) and J (k x 3, the jump
% of the acceleration at t). Within a segment containing t_m, every iteration
% subtracts the jump from the force values at the nodes after t_m, J in the
% acceleration rows and J (t - t_m) in the velocity rows (the velocity has a kink
% there), so the fit sees a smooth force; the jump's own contribution is added back
% in closed form, J (t - t_m)^2 / 2 to the position and J (t - t_m) to the velocity,
% at the nodes and at every output time. model.bi then holds the smooth part only
% (model.jumps records the jumps). Fpert is reduced the same way. Off by default
% (no field, or empty t): the code path is unchanged.
jt = [];  jJ = [];
if isfield(options, 'jumps') && ~isempty(options.jumps) && ~isempty(options.jumps.t)
    jt = options.jumps.t(:);  jJ = options.jumps.J;
    if size(X0, 1) > 1 && size(X0, 2) == 1, nx = numel(X0); else, nx = size(X0, 2); end
    if nx ~= 6 || size(jJ, 2) ~= 3 || size(jJ, 1) ~= numel(jt)
        error('odeMPGI:jumps', 'options.jumps needs a 6-state ODE and J of size numel(t) x 3');
    end
end
Fpert = [];
N = N-1; %because it's 0 - N in all places so if N is 32 and we don't deduct one we get 33 points.
% Mechanism-study options (see mgpi_setup): separate alphas for nodes and basis, and
% a node count M >= N+1. Defaults reproduce the single-alpha method exactly.
setup_opts = struct('alpha_nodes', alpha, 'alpha_basis', alpha, 'M', N+1);
if isfield(options, 'alpha_nodes') && ~isempty(options.alpha_nodes), setup_opts.alpha_nodes = options.alpha_nodes; end
if isfield(options, 'alpha_basis') && ~isempty(options.alpha_basis), setup_opts.alpha_basis = options.alpha_basis; end
if isfield(options, 'M')           && ~isempty(options.M),           setup_opts.M           = options.M;           end
if isfield(options, 'weights')     && ~isempty(options.weights),     setup_opts.weights     = options.weights;     end
if isfield(options, 'beta')        && ~isempty(options.beta),        setup_opts.beta        = options.beta;        end
if isfield(options, 'top_scale')   && ~isempty(options.top_scale),   setup_opts.top_scale   = options.top_scale;   end
alpha_basis = setup_opts.alpha_basis;
Mi = setup_opts.M - 1;   % node index range 0..Mi (Mi = N unless M is given)
tstart = 0;
tend = Sec;
if length(TSPAN) == 2
    output_length = Mi*ceil(TSPAN(end)/Sec)+1;
else
    output_length = length(TSPAN);
end
firstpos = 1;
lastpos = NaN;
vector_length = length(X0);
xout = NaN(output_length,vector_length);
xout(1,:) = X0;
tout = NaN(output_length,1);

if outputmodel
    model_length = floor(TSPAN(end)/Sec)+1;
    model_counter = 1;
    model.ts = zeros(model_length+1,1);
    model.ts(1) = 0;
    if ~isempty(jt), model.jumps = struct('t', jt, 'J', jJ); end
    model.bi = NaN(model_length,N+1,vector_length);
    model.alpha = ones(model_length,1)*alpha_basis;   % basis alpha: what evaluates bi
    model.alpha_nodes = setup_opts.alpha_nodes;
    model.iters = zeros(model_length, 1);
    if trace
        model.err_hist = cell(model_length, 1);
        model.F        = cell(model_length, 1);
        model.X        = cell(model_length, 1);
        model.Xprev    = cell(model_length, 1);
        model.tn       = cell(model_length, 1);
        model.Fpert    = cell(model_length, 1);
    end
else
    model = [];
end


% End-time tolerance: the loop advances by repeated addition of Sec, which can land
% within roundoff of TSPAN(end) (above, below or exactly on it). Any segment end
% within endtol of TSPAN(end) is the last one and is clamped to it; without this an
% exact landing left a zero-length segment that looped forever (vector TSPAN), and a
% landing just below added a tiny extra segment.
endtol = 1e-9 * Sec;
if Sec < TSPAN(end) - endtol
    lastrunflag = false;
else
    lastrunflag = true;
    tend = TSPAN(end);
end

%% Node/basis setup: reuse options.mgpi (see mgpi_setup) when it was built for the
%% same N, alphas and M; otherwise compute it here. Same numbers either way.
if mgpi_setup_matches(options, N+1, setup_opts)
    stp = options.mgpi;
else
    stp = mgpi_setup(N+1, alpha, setup_opts);
end
tau    = stp.tau;
A      = stp.A;
C      = stp.C;
P_     = stp.P_fwd;
coeffs = stp.coeffs;
powers = stp.powers;

if ~isfield(options,'xinit')
    [m,n] = size(X0);
    if m > 1 && n >=1 %this means it's a matrix, so we have different X's so X0 is not the boundery value but an initial guess.
        error("if you want an initial guess use xtinit")
    end
    if n == 1 && m ~=1 %it is a column instead of a vector.
        X0 = X0';
    end

    xinit = repmat(X0,[length(tau),1]); %innitial guess
else
    xinit = options.xinit;
end
X0 = [X0;zeros(N,length(X0))];

while true
    xold = xinit;%zeros(length(tau),length(X0)); %innitial guess
    om2 = (tend-tstart)/2;
    om1 = (tend+tstart)/2;
    P1 = om2*P_;
    %% Get the function g using picard iterations
    err = inf;
    i = 0;
    if trace
        hist = zeros(maxIter, 1);
        snap_taken = false(size(snap_levels));
        snaps = repmat(struct('level', NaN, 'iter', NaN, 'Fpert', [], 'Xeval', []), 1, numel(snap_levels));
        xprev = xold;
        tn = om2.*tau+om1;
    end
    while err > 1 && i<maxIter
        if save_pert
            [F, Fpert] = ODEFUN(om2.*tau+om1,xold);
        else
        F = ODEFUN(om2.*tau+om1,xold); % the VMPCM uses F = ode(input{:}).*omega2; because dx/dtau = dx/dt.dtau/dt, but APC seemed to have accounted for that in the next line
        end
        if ~isempty(jt)
            [F, Fpert, jseg] = jump_remove(F, Fpert, om2.*tau+om1, jt, jJ, tstart, tend);
        end
        bi = X0 + P1 * A * F;
        xnew = C*bi;
        if ~isempty(jt) && ~isempty(jseg)
            xnew = xnew + jump_add(om2.*tau+om1, jt(jseg), jJ(jseg, :));
        end
        if any(isnan(xnew),'all')
            warning("did not converge - exploaded")
            errorOutput = -2;
            tout = 0;
            xout = NaN(1, vector_length);  % Return consistent dimensions with NaN
            if trace
                model = trace_store(model, model_counter, hist(1:i), F, i+1, xnew, xold, tn, Fpert, snaps);
            end
            return
        end
        if strict_stop
            % Paper 1's test: every change <= AbsTol AND every relative change <= RelTol
            d_   = abs(xnew - xold);
            eAbs = max(d_, [], 'all');
            eRel = max(d_ ./ (max(abs(xnew), abs(xold)) + RelTol), [], 'all');
            err  = 2 * (eAbs > AbsTol || eRel > RelTol);   % > 1 until both hold
        else
            wt  = AbsTol + RelTol .* max(abs(xnew), abs(xold));
            err = max(abs(xnew - xold) ./ wt, [], 'all');
        end
        if trace
            hist(i+1) = max(abs(xnew - xold), [], 'all');
            for jl = find(~snap_taken & hist(i+1) < snap_levels)
                snaps(jl) = struct('level', snap_levels(jl), 'iter', i+1, 'Fpert', Fpert, 'Xeval', xold);
                snap_taken(jl) = true;
            end
            xprev = xold;
        end
        xold = xnew;
        i = i+1;
    end


    if i >= maxIter
        warning("did not converge")
        errorOutput = -1;
        tout = 0;
        xout = NaN(1, vector_length);  % Return consistent dimensions with NaN
        if trace
            model = trace_store(model, model_counter, hist(1:i), F, i, xold, xprev, tn, Fpert, snaps);
        end
        return
    end
    if trace
        model = trace_store(model, model_counter, hist(1:i), F, i, xold, xprev, tn, Fpert, snaps);
    end



    %% now evaluate at the required t's
    %for each t do x(t) = sum(beta_k*T_k(t))
    
    if length(TSPAN) ~= 2
        %evaluate at the points in TSPAN and return
        %find the relevant timespan
        if firstpos == 1
            relevantTSPAN = TSPAN(TSPAN <= tend & TSPAN >= tstart);
        else
            relevantTSPAN = TSPAN(TSPAN <= tend & TSPAN > tstart);
        end
        if isempty(relevantTSPAN)
            %firstpos = lastpos;
            tstart = tend;
            tend = tstart+Sec;
    
            if tend >= TSPAN(end) - endtol
                tend = TSPAN(end);
                lastrunflag = true;
            end
            X0 = xnew(end,:);
            xinit = repmat(X0,[length(tau),1]); %innitial guess
            X0 = [X0;zeros(N,length(X0))];

            continue
        end
        
        tau_ = -1 +2*(relevantTSPAN(:)'-tstart)/(tend-tstart);
        lastpos = firstpos + length (relevantTSPAN);
        tout(firstpos:lastpos-1) = relevantTSPAN;
        if alpha_basis == 0
            C_ = cos((0:N)'.*acos(tau_))'; %length(tau)xN+1
        else
            C_ = gegenbauer_eval(coeffs,powers,tau_);
        end
        xout_ = C_ * bi;
        if ~isempty(jt) && ~isempty(jseg)
            xout_ = xout_ + jump_add(relevantTSPAN(:)', jt(jseg), jJ(jseg, :));
        end
        xout(firstpos:lastpos-1,:) = xout_;
    else
        lastpos = firstpos+Mi;
        tout(firstpos:lastpos) = tstart + (tau+1)*(tend-tstart)/2;
        %xout_ = xnew;
        xout(firstpos:lastpos,:) = xnew;
    end
     
    if outputmodel
        model.bi(model_counter,:,:) = bi;
        model.iters(model_counter) = i;
        model_counter = model_counter+1;
        model.ts(model_counter) = tend;
    end
    if lastrunflag
        if outputmodel
            model.ts    = model.ts(1:model_counter);
            model.bi    = model.bi(1:model_counter-1,:,:);
            model.iters = model.iters(1:model_counter-1);
            % Rebuilt at the true segment count rather than sliced. model.bi,
            % model.iters and model.ts are assigned inside the loop, so MATLAB
            % grows them when the marching loop takes one more segment than the
            % preallocation estimate floor(TSPAN(end)/Sec)+1 predicted -- which
            % happens because the loop advances by repeated addition of Sec while
            % the estimate came from a division. model.alpha is written once
            % before the loop and never inside it, so it alone cannot grow, and
            % this trim then indexed past its end. alpha is constant for the whole
            % call, so reconstructing it at the correct size is exact.
            model.alpha = ones(model_counter-1,1)*alpha_basis;
            if trace
                model.err_hist = model.err_hist(1:model_counter-1);
                model.F        = model.F(1:model_counter-1);
                model.X        = model.X(1:model_counter-1);
                model.Xprev    = model.Xprev(1:model_counter-1);
                model.tn       = model.tn(1:model_counter-1);
            end
        end
        return
    end
    firstpos = lastpos;
    tstart = tend;
    tend = tstart+Sec;
    
    if tend >= TSPAN(end) - endtol
        tend = TSPAN(end);
        lastrunflag = true;
    end
    X0 = xnew(end,:);
    xinit = repmat(X0,[length(tau),1]); %innitial guess
    X0 = [X0;zeros(N,length(X0))];
end
end

function [F, Fpert, jseg] = jump_remove(F, Fpert, tn, jt, jJ, tstart, tend)
% Subtract the known jumps inside (tstart, tend) from the force at the nodes tn
% (F: one row per node, [v a]): J in the acceleration rows and J (t - t_m) in the
% velocity rows after t_m. jseg: indices of the jumps inside this segment.
jseg = find(jt > tstart & jt < tend);
tn = tn(:);
for m = jseg'
    dt = max(tn - jt(m), 0);
    after = tn > jt(m);
    F(:, 1:3) = F(:, 1:3) - dt * jJ(m, :);
    F(after, 4:6) = F(after, 4:6) - jJ(m, :);
    if ~isempty(Fpert), Fpert(after, :) = Fpert(after, :) - jJ(m, :); end
end
end

function dx = jump_add(t, jt, jJ)
% The jumps' own contribution to the state at times t: J (t - t_m)^2 / 2 to the
% position and J (t - t_m) to the velocity, for t > t_m.
t = t(:);
dx = zeros(numel(t), 6);
for m = 1:numel(jt)
    dt = max(t - jt(m), 0);
    dx(:, 1:3) = dx(:, 1:3) + 0.5 * dt.^2 * jJ(m, :);
    dx(:, 4:6) = dx(:, 4:6) + dt * jJ(m, :);
end
end

function model = trace_store(model, k, hist, F, iters, X, Xprev, tn, Fpert, snaps)
% Record one segment's trace. On a failed segment this also records the iteration
% count, which the success path stores later; the model is returned as is then.
% X: node states of the last iterate; Xprev: the iterate F was evaluated at; tn: node times.
model.err_hist{k} = hist;
model.F{k}        = F;
model.X{k}        = X;
model.Xprev{k}    = Xprev;
model.tn{k}       = tn;
model.Fpert{k}    = Fpert;   % [] unless options.save_pert
model.snaps{k}    = snaps;   % empty unless options.snap_levels
model.iters(k)    = iters;
end
