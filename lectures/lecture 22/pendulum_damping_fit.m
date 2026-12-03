% Damped nonlinear pendulum:  theta'' = -(g/L)*sin(theta) - c*theta'
% Simulate with RK4, then fit parameters with Gauss-Newton.
% Full-state measurements: x = [theta; omega] at every time step.
% Parameter vector: p = [c; g; L]

clear; clc;

% ----- True parameters and setup -----
p_true = [0.3; 9.81; 1.0];        % [c; g; L]
x0 = [deg2rad(120); 0];           % known initial [angle; angular velocity]
dt = 0.025;                       % time step [s]
N  = 400;                         % number of samples (10 s)

% ----- Noise-free "measured" data (full state) -----
y_data = simulate(p_true, x0, dt, N);
y_data = y_data + 0.001*randn(length(y_date),1);

% ----- Part 1: fit c only (g and L known) -----
p_guess = [0.1; 9.81; 1.0];
p_fit = gauss_newton(p_guess, 1, y_data, x0, dt, N);
fprintf('Part 1: fit c only\n');
fprintf('  true c = %.5f,  fitted c = %.5f\n\n', p_true(1), p_fit(1));

% ----- Part 2: try to fit c, g and L together -----
p_guess = [0.2; 12.0; 1.2];       % g, L both wrong; g/L = 10 is close
p_fit = gauss_newton(p_guess, [1 2 3], y_data, x0, dt, N);
fprintf('Part 2: fit c, g and L\n');
fprintf('  true:   c = %.4f, g = %.4f, L = %.4f, g/L = %.4f\n', p_true, p_true(2)/p_true(3));
fprintf('  fitted: c = %.4f, g = %.4f, L = %.4f, g/L = %.4f\n\n', p_fit,  p_fit(2)/p_fit(3));

% Why: the dynamics depend only on g/L, so the Jacobian columns for g and L
% are proportional. Measuring the full state doesn't help: J has rank 2,
% not 3, and one singular value is ~0.
J = jacobian(p_true, [1 2 3], x0, dt, N);
fprintf('  singular values of J: %s\n', mat2str(svd(J)', 4));
fprintf('  rank(J) = %d (3 parameters)\n', rank(J));


% ================= Functions =================

function y = simulate(p, x0, dt, N)
    % RK4 integration. Returns all states stacked into one column:
    % y = [theta_1; omega_1; theta_2; omega_2; ...]
    c = p(1); g = p(2); L = p(3);
    f = @(x) [x(2); -(g/L)*sin(x(1)) - c*x(2)];
    X = zeros(2, N);
    X(:, 1) = x0;
    for k = 2:N
        x  = X(:, k-1);
        k1 = f(x);
        k2 = f(x + dt/2*k1);
        k3 = f(x + dt/2*k2);
        k4 = f(x + dt*k3);
        X(:, k) = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
    end
    y = X(:);
end

function J = jacobian(p, idx, x0, dt, N)
    % Finite-difference Jacobian of the states w.r.t. the parameters in idx
    h = 1e-6;
    y0 = simulate(p, x0, dt, N);
    J = zeros(numel(y0), numel(idx));
    for j = 1:numel(idx)
        dp = zeros(size(p));
        dp(idx(j)) = h;
        J(:, j) = (simulate(p + dp, x0, dt, N) - y0) / h;
    end
end

function p = gauss_newton(p, idx, y_data, x0, dt, N)
    % Gauss-Newton on the parameters listed in idx; the others stay fixed
    for iter = 1:20
        r = y_data - simulate(p, x0, dt, N);       % residual (2N x 1)
        J = jacobian(p, idx, x0, dt, N);
        p(idx) = p(idx) + pinv(J) * r;             % least-squares step
    end
end
