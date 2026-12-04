function R = sysidDP(run, varargin)
%SYSIDDP  Nonlinear least-squares system ID for the double pendulum.
%
% This version is intentionally written to follow the system-identification
% development from Lecture 22 as closely as possible:
%
%   1. Write continuous-time dynamics       xdot = f(x,p)
%   2. Integrate one sample with RK4         x(k+1) = fd(x(k),p)
%   3. Form one-step prediction residuals   r = y - f(p)
%   4. Finite-difference the parameter Jacobian H = df/dp
%   5. Solve a Gauss-Newton least-squares problem for dp
%
% The lab proceeds in three stages:
%
%   A. Estimate only the two viscous-friction coefficients, assuming the
%      masses and lengths are known.
%
%   B. Try the natural full uniform-rod parameter vector
%
%          p_full = [m1; m2; L1; L2; c1; c2]
%
%      and inspect svd(H).  H is rank deficient because multiplying both
%      masses and both friction coefficients by the same constant leaves
%      the motion unchanged.
%
%   C. Remove that unidentifiable scale and use
%
%          p_red = [rho; L1; L2; eta1; eta2]
%
%      where rho = m2/m1, eta1 = c1/m1, eta2 = c2/m1.  The reduced
%      Jacobian should be full column rank for sufficiently rich data.
%
% USAGE
%
%   R = sysidDP("dp_run_20261202_1530.mat", ...
%               "m1", 0.20, "m2", 0.05)
%
% Options:
%   "m1"       nominal link-1 mass [kg]              (required)
%   "m2"       nominal link-2 mass [kg]              (required)
%   "c1"       initial pivot-friction guess [N*m*s]  (default 1e-4)
%   "c2"       initial elbow-friction guess [N*m*s]  (default 1e-4)
%   "g"        gravity [m/s^2]                       (default 9.81)
%   "MaxIter"  Gauss-Newton iterations               (default 10)
%   "Tol"      relative step tolerance               (default 1e-6)
%   "FDStep"   relative finite-difference step       (default 1e-6)
%   "Plot"     make singular-value / fit plots       (default true)
%
% The .mat file is expected to come from trackDoublePendulum.m and contain
% data.t_s, data.theta1_rad, data.theta2abs_rad, data.omega1_radps,
% data.omega2abs_radps, plus geom.L1_m and geom.L2_m.

    ip = inputParser;
    ip.FunctionName = 'sysidDP';
    addParameter(ip, 'm1', NaN);
    addParameter(ip, 'm2', NaN);
    addParameter(ip, 'c1', 1e-4);
    addParameter(ip, 'c2', 1e-4);
    addParameter(ip, 'g', 9.81);
    addParameter(ip, 'MaxIter', 10);
    addParameter(ip, 'Tol', 1e-6);
    addParameter(ip, 'FDStep', 1e-6);
    addParameter(ip, 'Plot', true);
    parse(ip, varargin{:});
    o = ip.Results;

    if ~(isfinite(o.m1) && o.m1 > 0 && isfinite(o.m2) && o.m2 > 0)
        error(['sysidDP requires positive nominal masses. Example: ' ...
               'sysidDP(run, "m1", 0.20, "m2", 0.05)']);
    end

    %% Load the measured state trajectory
    [t, X, L1, L2, name] = loadRun(run);

    % Keep only one-step transitions for which both measured states exist.
    dt = diff(t);
    good = all(isfinite(X(:,1:end-1)),1) & ...
           all(isfinite(X(:,2:end)),1) & ...
           isfinite(dt(:)') & dt(:)' > 0;

    X0 = X(:,1:end-1);
    X1 = X(:,2:end);
    X0 = X0(:,good);
    X1 = X1(:,good);
    dt = dt(good);

    if size(X0,2) < 20
        error('Too few valid one-step transitions for system identification.');
    end

    fprintf('\n============================================================\n');
    fprintf(' NONLINEAR SYSTEM ID: %s\n', name);
    fprintf(' %d valid one-step transitions\n', size(X0,2));
    fprintf(' measured lengths: L1 = %.4f m, L2 = %.4f m\n', L1, L2);
    fprintf('============================================================\n');

    % Stack the measured x(k+1) values into the y vector used in least squares.
    y = X1(:);

    %% ---------------------------------------------------------------------
    %  A. ESTIMATE ONLY FRICTION
    %  ---------------------------------------------------------------------
    % Mechanical parameters are held fixed at their nominal values.
    %
    %       p_fric = [c1; c2]
    %
    fprintf('\nA. FRICTION ONLY\n');
    fprintf('----------------\n');

    pFric0 = [o.c1; o.c2];
    predFric = @(p) stackedPredictions(X0, dt, ...
        @(x,h) rk4Step(x, p, h, @(xx,pp) dynamicsFriction(xx, pp, o.m1, o.m2, L1, L2, o.g)));

    HFric = finiteDifferenceJacobian(predFric, pFric0, o.FDStep);
    sFric = svd(HFric, 'econ');
    printSingularValues('friction-only H', sFric);

    [pFric, histFric] = gaussNewton(predFric, y, pFric0, ...
                                    o.MaxIter, o.Tol, o.FDStep);

    fprintf('friction estimate:\n');
    fprintf('  c1 = %.6g N*m*s\n', pFric(1));
    fprintf('  c2 = %.6g N*m*s\n', pFric(2));

    %% ---------------------------------------------------------------------
    %  B. TRY THE FULL PHYSICAL PARAMETER VECTOR
    %  ---------------------------------------------------------------------
    % Assume each link is a uniform rod:
    %
    %       J1 = (1/12)*m1*L1^2
    %       J2 = (1/12)*m2*L2^2
    %
    % Natural physical parameter vector:
    %
    %       p_full = [m1; m2; L1; L2; c1; c2]
    %
    % Before trying to fit it, inspect the singular values of H.
    %
    fprintf('\nB. FULL PHYSICAL PARAMETER VECTOR\n');
    fprintf('---------------------------------\n');

    pFull0 = [o.m1; o.m2; L1; L2; pFric];
    predFull = @(p) stackedPredictions(X0, dt, ...
        @(x,h) rk4Step(x, p, h, @(xx,pp) dynamicsFull(xx, pp, o.g)));

    HFull = finiteDifferenceJacobian(predFull, pFull0, o.FDStep);
    sFull = svd(HFull, 'econ');
    printSingularValues('full H', sFull);

    fprintf(['The full parameterization is structurally rank deficient.\n' ...
             'Scaling m1, m2, c1, and c2 by the same constant leaves\n' ...
             'the equations of motion unchanged.\n']);

    %% ---------------------------------------------------------------------
    %  C. REMOVE THE UNIDENTIFIABLE MASS SCALE
    %  ---------------------------------------------------------------------
    % Divide the equations of motion by m1 and define
    %
    %       rho  = m2/m1
    %       eta1 = c1/m1
    %       eta2 = c2/m1
    %
    % The reduced parameter vector is
    %
    %       p_red = [rho; L1; L2; eta1; eta2]
    %
    fprintf('\nC. REDUCED PARAMETER VECTOR\n');
    fprintf('---------------------------\n');

    pRed0 = [o.m2/o.m1; L1; L2; pFric(1)/o.m1; pFric(2)/o.m1];
    predRed = @(p) stackedPredictions(X0, dt, ...
        @(x,h) rk4Step(x, p, h, @(xx,pp) dynamicsReduced(xx, pp, o.g)));

    HRed = finiteDifferenceJacobian(predRed, pRed0, o.FDStep);
    sRed = svd(HRed, 'econ');
    printSingularValues('reduced H', sRed);

    [pRed, histRed] = gaussNewton(predRed, y, pRed0, ...
                                  o.MaxIter, o.Tol, o.FDStep);

    fprintf('reduced-parameter estimate:\n');
    fprintf('  rho  = m2/m1 = %.6g\n', pRed(1));
    fprintf('  L1           = %.6g m\n', pRed(2));
    fprintf('  L2           = %.6g m\n', pRed(3));
    fprintf('  eta1 = c1/m1 = %.6g m^2/s\n', pRed(4));
    fprintf('  eta2 = c2/m1 = %.6g m^2/s\n', pRed(5));

    %% Package results
    R = struct();
    R.name = name;
    R.frictionOnly.p0 = pFric0;
    R.frictionOnly.p = pFric;
    R.frictionOnly.singularValues = sFric;
    R.frictionOnly.history = histFric;

    R.full.p0 = pFull0;
    R.full.H = HFull;
    R.full.singularValues = sFull;

    R.reduced.p0 = pRed0;
    R.reduced.p = pRed;
    R.reduced.H = HRed;
    R.reduced.singularValues = sRed;
    R.reduced.history = histRed;

    if o.Plot
        makePlots(t, X, X0, X1, dt, pFric, pRed, ...
                  o.m1, o.m2, L1, L2, o.g, ...
                  sFric, sFull, sRed, histFric, histRed, name);
    end
end


%% ========================================================================
%  CONTINUOUS-TIME DYNAMICS
%  ========================================================================

function xdot = dynamicsFull(x, p, g)
% Full uniform-rod model.
%
%   x = [theta1; theta2; omega1; omega2]
%   p = [m1; m2; L1; L2; c1; c2]

    m1 = p(1);  m2 = p(2);
    L1 = p(3);  L2 = p(4);
    c1 = p(5);  c2 = p(6);

    % Uniform rods: COM at L/2 and J = m*L^2/12 about the COM.
    d1 = L1/2;
    d2 = L2/2;
    J1 = m1*L1^2/12;
    J2 = m2*L2^2/12;

    xdot = rigidBodyDynamics(x, m1, m2, L1, d1, d2, J1, J2, c1, c2, g);
end


function xdot = dynamicsFriction(x, p, m1, m2, L1, L2, g)
% Same model, but only friction is treated as unknown.
%
%   p = [c1; c2]

    c1 = p(1);  c2 = p(2);
    d1 = L1/2;
    d2 = L2/2;
    J1 = m1*L1^2/12;
    J2 = m2*L2^2/12;

    xdot = rigidBodyDynamics(x, m1, m2, L1, d1, d2, J1, J2, c1, c2, g);
end


function xdot = dynamicsReduced(x, p, g)
% Reduced uniform-rod model after dividing the equations by m1.
%
%   p = [rho; L1; L2; eta1; eta2]
%
%   rho  = m2/m1
%   eta1 = c1/m1
%   eta2 = c2/m1

    rho  = p(1);
    L1   = p(2);
    L2   = p(3);
    eta1 = p(4);
    eta2 = p(5);

    th1 = x(1);  th2 = x(2);
    w1  = x(3);  w2  = x(4);

    delta = th2 - th1;
    wr = w2 - w1;

    % These are the mass-matrix / force coefficients after division by m1.
    a = L1^2*(1/3 + rho);
    b = rho*L2/2;
    c = rho*L2^2/3;
    kgrav = L1*(1/2 + rho);

    M = [a,                L1*b*cos(delta); ...
         L1*b*cos(delta),  c];

    h = [-L1*b*sin(delta)*w2^2 + g*kgrav*sin(th1) + eta1*w1 - eta2*wr; ...
          L1*b*sin(delta)*w1^2 + g*b*sin(th2)     + eta2*wr];

    qdd = -M \ h;
    xdot = [w1; w2; qdd];
end


function xdot = rigidBodyDynamics(x, m1, m2, L1, d1, d2, J1, J2, c1, c2, g)
% Two-link dynamics using absolute angles measured from downward vertical.

    th1 = x(1);  th2 = x(2);
    w1  = x(3);  w2  = x(4);

    delta = th2 - th1;
    wr = w2 - w1;

    % Kinetic-energy coefficients.
    a = J1 + m1*d1^2 + m2*L1^2;
    b = m2*d2;
    c = J2 + m2*d2^2;

    % Gravity coefficient multiplying sin(theta1).
    kgrav = m1*d1 + m2*L1;

    M = [a,                L1*b*cos(delta); ...
         L1*b*cos(delta),  c];

    h = [-L1*b*sin(delta)*w2^2 + g*kgrav*sin(th1) + c1*w1 - c2*wr; ...
          L1*b*sin(delta)*w1^2 + g*b*sin(th2)     + c2*wr];

    qdd = -M \ h;
    xdot = [w1; w2; qdd];
end


%% ========================================================================
%  DISCRETE-TIME DYNAMICS: ONE RK4 STEP
%  ========================================================================

function xnext = rk4Step(x, p, dt, dynamics)
%RK4STEP  x(k+1) = fd(x(k),p) using fourth-order Runge-Kutta.

    k1 = dynamics(x,             p);
    k2 = dynamics(x + dt*k1/2,  p);
    k3 = dynamics(x + dt*k2/2,  p);
    k4 = dynamics(x + dt*k3,    p);

    xnext = x + dt*(k1 + 2*k2 + 2*k3 + k4)/6;
end


function yhat = stackedPredictions(X0, dt, oneStep)
% Stack fd(x(k),p) for all measured x(k).  The parameter dependence is
% already captured by the oneStep function handle supplied by the caller.

    N = size(X0,2);
    Xhat = zeros(4,N);
    for k = 1:N
        Xhat(:,k) = oneStep(X0(:,k), dt(k));
    end
    yhat = Xhat(:);
end


%% ========================================================================
%  FINITE-DIFFERENCE PARAMETER JACOBIAN
%  ========================================================================

function H = finiteDifferenceJacobian(fun, p, relStep)
%FINITEDIFFERENCEJACOBIAN  Forward-difference Jacobian df/dp.
%
% Column j is
%
%       H(:,j) ~= [f(p + h_j*e_j) - f(p)] / h_j
%
% with a relative perturbation so differently scaled parameters receive
% appropriately sized finite-difference steps.

    f0 = fun(p);
    H = zeros(numel(f0), numel(p));

    for j = 1:numel(p)
        h = relStep*max(1, abs(p(j)));
        dp = zeros(size(p));
        dp(j) = h;
        H(:,j) = (fun(p + dp) - f0)/h;
    end
end


%% ========================================================================
%  GAUSS-NEWTON NONLINEAR LEAST SQUARES
%  ========================================================================

function [p, hist] = gaussNewton(prediction, y, p0, maxIter, tol, fdStep)
%GAUSSNEWTON  Solve min_p 1/2 ||y - prediction(p)||^2.
%
% Let
%
%       r = y - prediction(p)
%       H = d prediction(p) / dp
%
% Then
%
%       r(p + dp) ~= r(p) - H*dp
%
% and the Gauss-Newton step solves
%
%       min_dp  1/2 ||r - H*dp||^2.
%
% The normal equations are
%
%       (H'*H)*dp = H'*r.
%
% MATLAB's backslash solves the least-squares problem directly, so we use
%
%       dp = H \ r
%
% rather than explicitly forming H'*H.

    p = p0(:);
    hist.cost = nan(maxIter+1,1);
    hist.step = nan(maxIter,1);

    fprintf('\nGauss-Newton iterations\n');
    fprintf(' iter          cost          ||dp||\n');

    for iter = 1:maxIter
        yhat = prediction(p);
        r = y - yhat;
        H = finiteDifferenceJacobian(prediction, p, fdStep);

        cost = 0.5*(r'*r);
        dp = H \ r;

        hist.cost(iter) = cost;
        hist.step(iter) = norm(dp);

        fprintf(' %3d    %12.5e    %10.3e\n', iter, cost, norm(dp));

        p = p + dp;

        if norm(dp) <= tol*(1 + norm(p))
            break
        end
    end

    yhat = prediction(p);
    r = y - yhat;
    hist.cost(iter+1) = 0.5*(r'*r);
    hist.cost = hist.cost(1:iter+1);
    hist.step = hist.step(1:iter);
end


%% ========================================================================
%  DATA LOADING AND PLOTS
%  ========================================================================

function [t, X, L1, L2, name] = loadRun(run)
    run = string(run);
    [folder, name, ext] = fileparts(run);
    if ext == ""
        run = fullfile(folder, name + ".mat");
    end
    if ~isfile(run)
        error('Cannot find %s.', run);
    end

    S = load(run, 'data', 'geom');
    if ~isfield(S, 'data') || ~isfield(S, 'geom')
        error('%s must contain data and geom structs.', run);
    end

    D = S.data;
    G = S.geom;

    needed = {'t_s','theta1_rad','theta2abs_rad', ...
              'omega1_radps','omega2abs_radps'};
    for j = 1:numel(needed)
        if ~ismember(needed{j}, D.Properties.VariableNames)
            error('Missing data.%s in %s.', needed{j}, run);
        end
    end
    if ~isfield(G, 'L1_m') || ~isfield(G, 'L2_m')
        error('geom.L1_m and geom.L2_m are required.');
    end

    t = D.t_s(:)';
    X = [D.theta1_rad(:)'; ...
         D.theta2abs_rad(:)'; ...
         D.omega1_radps(:)'; ...
         D.omega2abs_radps(:)'];

    L1 = G.L1_m;
    L2 = G.L2_m;
end


function printSingularValues(label, s)
    fprintf('%s singular values:\n', label);
    fprintf('  ');
    fprintf('%.3e  ', s);
    fprintf('\n');
    if ~isempty(s)
        fprintf('  sigma_min/sigma_max = %.3e\n', s(end)/s(1));
    end
end


function makePlots(t, X, X0, X1, dt, pFric, pRed, ...
                   m1, m2, L1, L2, g, ...
                   sFric, sFull, sRed, histFric, histRed, name)

    figure('Name', 'Parameter Jacobian singular values');
    semilogy(1:numel(sFric), sFric, 'o-', ...
             1:numel(sFull), sFull, 's-', ...
             1:numel(sRed),  sRed,  'd-', 'LineWidth', 1.2);
    grid on;
    xlabel('singular-value index');
    ylabel('singular value');
    legend('friction only', 'full physical', 'reduced', 'Location', 'best');
    title('Singular values of H');

    figure('Name', 'Gauss-Newton convergence');
    semilogy(0:numel(histFric.cost)-1, histFric.cost, 'o-', ...
             0:numel(histRed.cost)-1,  histRed.cost,  's-', 'LineWidth', 1.2);
    grid on;
    xlabel('Gauss-Newton iteration');
    ylabel('1/2 ||r||^2');
    legend('friction only', 'reduced model', 'Location', 'best');
    title('One-step prediction loss');

    % One-step predictions after the friction-only fit.
    predF = @(x,h) rk4Step(x, pFric, h, ...
        @(xx,pp) dynamicsFriction(xx, pp, m1, m2, L1, L2, g));
    XF = zeros(size(X1));
    for k = 1:size(X0,2)
        XF(:,k) = predF(X0(:,k), dt(k));
    end

    % One-step predictions after the reduced-model fit.
    predR = @(x,h) rk4Step(x, pRed, h, @(xx,pp) dynamicsReduced(xx, pp, g));
    XR = zeros(size(X1));
    for k = 1:size(X0,2)
        XR(:,k) = predR(X0(:,k), dt(k));
    end

    figure('Name', 'One-step prediction errors', 'Position', [120 120 900 700]);
    labels = {'\theta_1','\theta_2','\omega_1','\omega_2'};
    units  = {'rad','rad','rad/s','rad/s'};
    for j = 1:4
        subplot(2,2,j);
        histogram(X1(j,:) - XF(j,:), 40, 'DisplayStyle', 'stairs'); hold on;
        histogram(X1(j,:) - XR(j,:), 40, 'DisplayStyle', 'stairs');
        grid on;
        xlabel(['prediction error [' units{j} ']']);
        ylabel('count');
        title(labels{j});
        if j == 1
            legend('friction only', 'reduced model', 'Location', 'best');
        end
    end
    sgtitle("One-step prediction errors: " + string(name), 'Interpreter', 'none');

    % Plot the measured state trajectory for context.
    figure('Name', 'Measured state trajectory', 'Position', [150 150 900 700]);
    for j = 1:4
        subplot(2,2,j);
        plot(t, X(j,:), 'LineWidth', 1);
        grid on;
        xlabel('time [s]');
        ylabel(units{j});
        title(labels{j});
    end
    sgtitle(string(name), 'Interpreter', 'none');
end
