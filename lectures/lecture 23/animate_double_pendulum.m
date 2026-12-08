function animate_double_pendulum(tsoln, xsoln, speed)
% ANIMATE_DOUBLE_PENDULUM  Animate a double pendulum trajectory.
%   animate_double_pendulum(tsoln, xsoln)
%   animate_double_pendulum(tsoln, xsoln, speed)
%
%   tsoln : N x 1 time vector from ode45
%   xsoln : N x 8 states [q1; q2; v1; v2] from ode45
%   speed : playback speed multiplier (default 1 = real time)

    if nargin < 3, speed = 1; end

    q1 = xsoln(:,1:2);
    q2 = xsoln(:,3:4);

    L = max(sqrt(sum(q2.^2,2))) * 1.1;

    fig = figure('Name','Double pendulum');
    clf; hold on; axis equal; box on;
    axis([-L L -L L]);
    xlabel('x'); ylabel('y');

    trail = plot(NaN, NaN, '-', 'Color', [0.6 0.6 1.0]);
    rods  = plot([0 q1(1,1) q2(1,1)], [0 q1(1,2) q2(1,2)], 'k-', 'LineWidth', 2);
    pivot = plot(0, 0, 'ks', 'MarkerFaceColor', 'k'); %#ok<NASGU>
    mass1 = plot(q1(1,1), q1(1,2), 'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.85 0.33 0.10], 'MarkerEdgeColor', 'k');
    mass2 = plot(q2(1,1), q2(1,2), 'o', 'MarkerSize', 10, 'MarkerFaceColor', [0.00 0.45 0.74], 'MarkerEdgeColor', 'k');
    ttl = title(sprintf('t = %.2f s', tsoln(1)));

    trailLen = 200;           % number of past samples shown in the trail
    tic;
    k = 1;
    N = numel(tsoln);
    while k <= N && ishandle(fig)
        % Pick the sample matching wall-clock time (skips frames if drawing is slow)
        tNow = tsoln(1) + toc*speed;
        k = find(tsoln <= tNow, 1, 'last');
        if isempty(k), k = 1; end

        i0 = max(1, k - trailLen);
        set(trail, 'XData', q2(i0:k,1), 'YData', q2(i0:k,2));
        set(rods,  'XData', [0 q1(k,1) q2(k,1)], 'YData', [0 q1(k,2) q2(k,2)]);
        set(mass1, 'XData', q1(k,1), 'YData', q1(k,2));
        set(mass2, 'XData', q2(k,1), 'YData', q2(k,2));
        set(ttl,   'String', sprintf('t = %.2f s', tsoln(k)));
        drawnow limitrate;

        if k == N, break; end
    end
end
