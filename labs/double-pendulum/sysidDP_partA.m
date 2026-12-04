function R = sysidDP_partA(run, varargin)
%SYSIDDP_PARTA  Part A: estimate only the two viscous-friction coefficients.
%
%   R = sysidDP_partA("dp_run_20261202_1530.mat", ...
%                     "m1", 0.20, "m2", 0.05)
%
% Optional:
%   "PredictionHorizon", N   use N-step rollout prediction errors
%                            (default N = 1)
%
% We assume the links are uniform rods and treat m1, m2, L1, and L2 as
% known. The unknown parameter vector is
%
%       p = [c1; c2]
%
% The model follows the Lecture 22 workflow:
%
%   xdot = f(x,p)
%   x(k+1) = fd(x(k),p)       using RK4
%   r(p) = x_meas - x_pred
%   min_p ||r(p)||^2          using lsqnonlin
%
% For PredictionHorizon = N, each rollout starts from a measured state
% x(k), then predicts N steps forward WITHOUT resetting to the measurements.
% PredictionHorizon = 1 gives the original one-step prediction loss.
%
% We also compute the finite-difference parameter Jacobian H and inspect
% its singular values before fitting.

    ip = inputParser;
    addParameter(ip, 'm1', NaN);
    addParameter(ip, 'm2', NaN);
    addParameter(ip, 'c1', 1e-4);
    addParameter(ip, 'c2', 1e-4);
    addParameter(ip, 'g', 9.81);
    addParameter(ip, 'PredictionHorizon', 1);
    addParameter(ip, 'FDStep', 1e-6);
    addParameter(ip, 'MaxIter', 20);
    addParameter(ip, 'Tol', 1e-6);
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
    if exist('lsqnonlin', 'file') ~= 2
        error('Part A requires lsqnonlin from Optimization Toolbox.');
    end

    horizon = round(o.PredictionHorizon);
    [t, X, L1, L2, name] = loadRun(run);
    [starts, y] = predictionWindows(t, X, horizon);

    p0 = [o.c1; o.c2];
    dynamics = @(x,p) dynamicsFriction(x, p, o.m1, o.m2, L1, L2, o.g);
    prediction = @(p) stackedPredictions(t, X, starts, horizon, p, dynamics);

    H = finiteDifferenceJacobian(prediction, p0, o.FDStep);
    s = svd(H, 'econ');

    fprintf('\nPART A: FRICTION ONLY\n');
    fprintf('---------------------\n');
    fprintf('prediction horizon: %d step(s)\n', horizon);
    printSingularValues(s);

    residual = @(p) y - prediction(p);
    opts = optimoptions('lsqnonlin', ...
        'Algorithm', 'levenberg-marquardt', ...
        'Display', 'iter', ...
        'MaxIterations', o.MaxIter, ...
        'StepTolerance', o.Tol, ...
        'FunctionTolerance', o.Tol);

    [p, resnorm, residualFinal, exitflag, output] = ...
        lsqnonlin(residual, p0, [], [], opts);

    fprintf('\nEstimated friction coefficients:\n');
    fprintf('  c1 = %.6g N*m*s\n', p(1));
    fprintf('  c2 = %.6g N*m*s\n', p(2));

    R = struct('p0', p0, 'p', p, 'H', H, 'singularValues', s, ...
               'predictionHorizon', horizon, 'resnorm', resnorm, ...
               'residual', residualFinal, 'exitflag', exitflag, 'output', output);

    if o.Plot
        figure('Name', 'Part A: singular values');
        semilogy(1:numel(s), s, 'o-', 'LineWidth', 1.2);
        grid on; xlabel('singular-value index'); ylabel('singular value');
        title(sprintf('Part A: singular values of H (%d-step)', horizon));

        plotPredictionErrors(residualFinal, horizon, ...
            "Part A: " + string(name));
    end
end

function xdot = dynamicsFriction(x, p, m1, m2, L1, L2, g)
    c1 = p(1); c2 = p(2);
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

function [starts, y] = predictionWindows(t, X, horizon)
    N = size(X,2);
    starts = zeros(1,0);
    Y = zeros(4*horizon,0);
    for k = 1:N-horizon
        idx = k:(k+horizon);
        dt = diff(t(idx));
        if all(isfinite(X(:,idx)), 'all') && all(isfinite(dt)) && all(dt > 0)
            starts(end+1) = k; %#ok<AGROW>
            Y(:,end+1) = reshape(X(:,k+1:k+horizon), [], 1); %#ok<AGROW>
        end
    end
    if isempty(starts)
        error('No valid %d-step prediction windows in this run.', horizon);
    end
    y = Y(:);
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

function plotPredictionErrors(r, horizon, figureTitle)
    E = reshape(r, 4, horizon, []);
    labels = {'\theta_1','\theta_2','\omega_1','\omega_2'};
    figure('Name', char(figureTitle + " prediction errors"));
    for j = 1:4
        subplot(2,2,j);
        histogram(reshape(E(j,:,:), [], 1), 40);
        grid on; title(labels{j}); xlabel('prediction error');
    end
    sgtitle(sprintf('%s, %d-step rollouts', figureTitle, horizon), 'Interpreter', 'none');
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
