function R = sysidDP_partB(run, varargin)
%SYSIDDP_PARTB  Part B: test identifiability of the full physical model.
%
%   R = sysidDP_partB("dp_run_20261202_1530.mat", ...
%                     "m1", 0.20, "m2", 0.05)
%
% Optional:
%   "PredictionHorizon", N   use N-step rollout predictions when forming H
%                            (default N = 1)
%
% Assume each link is a uniform rod and try the natural parameter vector
%
%       p = [m1; m2; L1; L2; c1; c2].
%
% This part does NOT run a nonlinear least-squares fit. Instead, it forms
% the finite-difference parameter Jacobian
%
%       H = d prediction / d p
%
% and inspects svd(H). For PredictionHorizon = N, each prediction starts
% from measured x(k), rolls forward N steps without resetting, and includes
% all N predicted states in H.

    ip = inputParser;
    addParameter(ip, 'm1', NaN);
    addParameter(ip, 'm2', NaN);
    addParameter(ip, 'c1', 1e-4);
    addParameter(ip, 'c2', 1e-4);
    addParameter(ip, 'g', 9.81);
    addParameter(ip, 'PredictionHorizon', 1);
    addParameter(ip, 'FDStep', 1e-6);
    addParameter(ip, 'Plot', true);
    parse(ip, varargin{:});
    o = ip.Results;

    if ~(isfinite(o.m1) && o.m1 > 0 && isfinite(o.m2) && o.m2 > 0)
        error('Provide positive nominal masses with "m1" and "m2".');
    end
    if ~(isscalar(o.PredictionHorizon) && isfinite(o.PredictionHorizon) && ...
            o.PredictionHorizon >= 1 && o.PredictionHorizon == round(o.PredictionHorizon))
        error('PredictionHorizon must be a positive integer.');
    end

    horizon = round(o.PredictionHorizon);
    [t, X, L1, L2, name] = loadRun(run);
    starts = predictionStarts(t, X, horizon);

    p0 = [o.m1; o.m2; L1; L2; o.c1; o.c2];
    dynamics = @(x,p) dynamicsFull(x, p, o.g);
    prediction = @(p) stackedPredictions(t, X, starts, horizon, p, dynamics);

    H = finiteDifferenceJacobian(prediction, p0, o.FDStep);
    s = svd(H, 'econ');

    fprintf('\nPART B: FULL PHYSICAL PARAMETER VECTOR\n');
    fprintf('--------------------------------------\n');
    fprintf('p = [m1; m2; L1; L2; c1; c2]\n');
    fprintf('prediction horizon: %d step(s)\n', horizon);
    printSingularValues(s);
    fprintf(['\nThe tiny singular value is structural, not just poor excitation.\n' ...
             'Scaling m1, m2, c1, and c2 by the same constant leaves\n' ...
             'the equations of motion unchanged.\n']);

    R = struct('p0', p0, 'H', H, 'singularValues', s, ...
               'predictionHorizon', horizon);

    if o.Plot
        figure('Name', 'Part B: singular values');
        semilogy(1:numel(s), s, 'o-', 'LineWidth', 1.2);
        grid on; xlabel('singular-value index'); ylabel('singular value');
        title(sprintf('Part B: singular values of H (%d-step), %s', ...
              horizon, name), 'Interpreter', 'none');
    end
end

function xdot = dynamicsFull(x, p, g)
    m1 = p(1); m2 = p(2); L1 = p(3); L2 = p(4); c1 = p(5); c2 = p(6);
    d1 = L1/2; d2 = L2/2;
    J1 = m1*L1^2/12;
    J2 = m2*L2^2/12;
    xdot = rigidBodyDynamics(x, m1, m2, L1, d1, d2, J1, J2, c1, c2, g);
end

function xdot = rigidBodyDynamics(x, m1, m2, L1, d1, d2, J1, J2, c1, c2, g)
    th1 = x(1); th2 = x(2); w1 = x(3); w2 = x(4);
    delta = th2 - th1; wr = w2 - w1;

    a = J1 + m1*d1^2 + m2*L1^2;
    b = m2*d2;
    c = J2 + m2*d2^2;
    kgrav = m1*d1 + m2*L1;

    M = [a, L1*b*cos(delta); L1*b*cos(delta), c];
    h = [-L1*b*sin(delta)*w2^2 + g*kgrav*sin(th1) + c1*w1 - c2*wr; ...
          L1*b*sin(delta)*w1^2 + g*b*sin(th2)     + c2*wr];

    qdd = -M \ h;
    xdot = [w1; w2; qdd];
end

function xnext = rk4Step(x, p, dt, dynamics)
    k1 = dynamics(x, p);
    k2 = dynamics(x + dt*k1/2, p);
    k3 = dynamics(x + dt*k2/2, p);
    k4 = dynamics(x + dt*k3, p);
    xnext = x + dt*(k1 + 2*k2 + 2*k3 + k4)/6;
end

function yhat = stackedPredictions(t, X, starts, horizon, p, dynamics)
    nWin = numel(starts);
    Yhat = zeros(4*horizon, nWin);
    for i = 1:nWin
        k = starts(i);
        xhat = X(:,k);
        block = zeros(4,horizon);
        for j = 1:horizon
            dt = t(k+j) - t(k+j-1);
            xhat = rk4Step(xhat, p, dt, dynamics);
            block(:,j) = xhat;
        end
        Yhat(:,i) = block(:);
    end
    yhat = Yhat(:);
end

function starts = predictionStarts(t, X, horizon)
    N = size(X,2);
    starts = zeros(1,0);
    for k = 1:N-horizon
        idx = k:(k+horizon);
        dt = diff(t(idx));
        if all(isfinite(X(:,idx)), 'all') && all(isfinite(dt)) && all(dt > 0)
            starts(end+1) = k; %#ok<AGROW>
        end
    end
    if isempty(starts)
        error('No valid %d-step prediction windows in this run.', horizon);
    end
end

function H = finiteDifferenceJacobian(fun, p, relStep)
    f0 = fun(p);
    H = zeros(numel(f0), numel(p));
    for j = 1:numel(p)
        h = relStep*max(1, abs(p(j)));
        dp = zeros(size(p)); dp(j) = h;
        H(:,j) = (fun(p + dp) - f0)/h;
    end
end

function [t, X, L1, L2, name] = loadRun(run)
    run = string(run); [folder, name, ext] = fileparts(run);
    if ext == "", run = fullfile(folder, name + ".mat"); end
    S = load(run, 'data', 'geom'); D = S.data; G = S.geom;
    t = D.t_s(:)';
    X = [D.theta1_rad(:)'; D.theta2abs_rad(:)'; ...
         D.omega1_radps(:)'; D.omega2abs_radps(:)'];
    L1 = G.L1_m; L2 = G.L2_m;
end

function printSingularValues(s)
    fprintf('singular values of H:\n  '); fprintf('%.3e  ', s); fprintf('\n');
    fprintf('sigma_min/sigma_max = %.3e\n', s(end)/s(1));
end
