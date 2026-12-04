function R = sysidDP_partA(run, varargin)
%SYSIDDP_PARTA  Part A: estimate only the two viscous-friction coefficients.
%
%   R = sysidDP_partA("dp_run_20261202_1530.mat", ...
%                     "m1", 0.20, "m2", 0.05)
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
%   r(p) = x_meas(k+1) - fd(x_meas(k),p)
%   min_p ||r(p)||^2          using lsqnonlin
%
% We also compute the finite-difference parameter Jacobian H = d fd / dp
% and inspect its singular values before fitting.

    ip = inputParser;
    addParameter(ip, 'm1', NaN);
    addParameter(ip, 'm2', NaN);
    addParameter(ip, 'c1', 1e-4);
    addParameter(ip, 'c2', 1e-4);
    addParameter(ip, 'g', 9.81);
    addParameter(ip, 'FDStep', 1e-6);
    addParameter(ip, 'MaxIter', 20);
    addParameter(ip, 'Tol', 1e-6);
    addParameter(ip, 'Plot', true);
    parse(ip, varargin{:});
    o = ip.Results;

    if ~(isfinite(o.m1) && o.m1 > 0 && isfinite(o.m2) && o.m2 > 0)
        error('Provide positive nominal masses with "m1" and "m2".');
    end
    if exist('lsqnonlin', 'file') ~= 2
        error('Part A requires lsqnonlin from Optimization Toolbox.');
    end

    [t, X, L1, L2, name] = loadRun(run);
    [X0, X1, dt] = validTransitions(t, X);
    y = X1(:);

    p0 = [o.c1; o.c2];
    prediction = @(p) stackedPredictions(X0, dt, p, ...
        @(x,pp) dynamicsFriction(x, pp, o.m1, o.m2, L1, L2, o.g));

    H = finiteDifferenceJacobian(prediction, p0, o.FDStep);
    s = svd(H, 'econ');

    fprintf('\nPART A: FRICTION ONLY\n');
    fprintf('---------------------\n');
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
               'resnorm', resnorm, 'residual', residualFinal, ...
               'exitflag', exitflag, 'output', output);

    if o.Plot
        figure('Name', 'Part A: singular values');
        semilogy(1:numel(s), s, 'o-', 'LineWidth', 1.2);
        grid on; xlabel('singular-value index'); ylabel('singular value');
        title('Part A: singular values of H');

        Xhat = reshape(prediction(p), 4, []);
        figure('Name', 'Part A: one-step prediction errors');
        labels = {'\theta_1','\theta_2','\omega_1','\omega_2'};
        for j = 1:4
            subplot(2,2,j);
            histogram(X1(j,:) - Xhat(j,:), 40);
            grid on; title(labels{j}); xlabel('one-step prediction error');
        end
        sgtitle("Part A: " + string(name), 'Interpreter', 'none');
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

function yhat = stackedPredictions(X0, dt, p, dynamics)
    N = size(X0,2); Xhat = zeros(4,N);
    for k = 1:N
        Xhat(:,k) = rk4Step(X0(:,k), p, dt(k), dynamics);
    end
    yhat = Xhat(:);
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

function [X0, X1, dt] = validTransitions(t, X)
    dt = diff(t);
    good = all(isfinite(X(:,1:end-1)),1) & all(isfinite(X(:,2:end)),1) & ...
           isfinite(dt(:)') & dt(:)' > 0;
    X0 = X(:,1:end-1); X1 = X(:,2:end);
    X0 = X0(:,good); X1 = X1(:,good); dt = dt(good);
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
