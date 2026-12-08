function animate_pendulum(tsoln, xsoln, speed)
% ANIMATE_PENDULUM  Animate a single pendulum trajectory.
%   animate_pendulum(tsoln, xsoln)
%   animate_pendulum(tsoln, xsoln, speed)
%
%   tsoln : N x 1 time vector from ode45
%   xsoln : N x 4 states [q; v] from ode45
%   speed : playback speed multiplier (default 1 = real time)

    if nargin < 3, speed = 1; end

    q = xsoln(:,1:2);

    L = max(sqrt(sum(q.^2,2))) * 1.2;

    fig = figure('Name','Pendulum');
    clf; hold on; axis equal; box on;
    axis([-L L -L L]);
    xlabel('x'); ylabel('y');

    trail = plot(NaN, NaN, '-', 'Color', [0.6 0.6 1.0]);
    rod   = plot([0 q(1,1)], [0 q(1,2)], 'k-', 'LineWidth', 2);
    pivot = plot(0, 0, 'ks', 'MarkerFaceColor', 'k'); %#ok<NASGU>
    mass  = plot(q(1,1), q(1,2), 'o', 'MarkerSize', 12, 'MarkerFaceColor', [0.00 0.45 0.74], 'MarkerEdgeColor', 'k');
    ttl = title(sprintf('t = %.2f s', tsoln(1)));

    trailLen = 20;            % number of past samples shown in the trail
    tic;
    k = 1;
    N = numel(tsoln);
    while k <= N && ishandle(fig)
        % Pick the sample matching wall-clock time (skips frames if drawing is slow)
        tNow = tsoln(1) + toc*speed;
        k = find(tsoln <= tNow, 1, 'last');
        if isempty(k), k = 1; end

        i0 = max(1, k - trailLen);
        set(trail, 'XData', q(i0:k,1), 'YData', q(i0:k,2));
        set(rod,   'XData', [0 q(k,1)], 'YData', [0 q(k,2)]);
        set(mass,  'XData', q(k,1), 'YData', q(k,2));
        set(ttl,   'String', sprintf('t = %.2f s', tsoln(k)));
        drawnow limitrate;

        if k == N, break; end
    end
end
