function animateDP(run, varargin)
%ANIMATEDP  Play back a run recorded by trackDoublePendulum.m.
%
%   animateDP("dp_run_20261202_1530")
%   animateDP("dp_run_20261202_1530", "Speed", 0.25, "Start", 2, "Stop", 8)
%   animateDP("dp_run_20261202_1530", "Export", "run_playback.mp4")
%
%   Left: the recorded video, if one was saved, with the tracked stickers
%   (circles) and the fitted model (white links) drawn on top -- a direct
%   check of the tracking. Right: the pendulum in metres with gravity
%   down, and the tip's recent path. Times come from the .mat file, so
%   playback is true to the camera clock whatever frame rate the video
%   file is labelled with.
%
%   Options (name, value):
%     "Speed"   playback speed, 1 = real time (default 1)
%     "Trail"   length of the tip's path to show [s] (default 1)
%     "Start", "Stop"   time range to play [s] (default: whole run)
%     "Video"   show the recorded video if there is one (default true)
%     "Export"  file name: write the playback to an MP4 instead of
%               playing it live

    ip = inputParser;
    ip.FunctionName = 'animateDP';
    addParameter(ip, 'Speed', 1);
    addParameter(ip, 'Trail', 1);
    addParameter(ip, 'Start', 0);
    addParameter(ip, 'Stop', Inf);
    addParameter(ip, 'Video', true);
    addParameter(ip, 'Export', "");
    parse(ip, varargin{:});
    o = ip.Results;

    run = string(run);
    [p, b] = fileparts(run);
    base = fullfile(p, b);
    if ~isfile(base + ".mat")
        error('animateDP: cannot find %s.mat', base);
    end
    M = load(base + ".mat", 'data', 'geom', 'raw', 'CFG');
    D = M.data;  G = M.geom;  Rw = M.raw;
    t  = D.t_s;  n = numel(t);
    x1 = D.x1_m; y1 = D.y1_m; x2 = D.x2_m; y2 = D.y2_m;
    th1 = D.theta1_rad;  th2 = D.theta2abs_rad;

    % The video, if one was recorded. It is saved next to the .mat file.
    vr = [];
    if o.Video && isfield(Rw, 'videoFile') && strlength(string(Rw.videoFile)) > 0
        vf = fullfile(p, string(Rw.videoFile));
        if isfile(vf)
            vr = VideoReader(vf);
        else
            fprintf('Video %s not found next to the .mat file; showing the model only.\n', ...
                    string(Rw.videoFile));
        end
    end
    hasVid = ~isempty(vr);
    if hasVid && isfield(M, 'CFG') && isfield(M.CFG, 'rectifyTilt') && M.CFG.rectifyTilt
        fprintf(['Note: this run used tilt rectification, so the model drawn on ' ...
                 'the video is approximate.\n']);
    end

    % Metres (gravity frame) back to image pixels: undo the camera-roll
    % rotation, scale, and flip y (image rows run downward).
    roll = 0;
    if G.zeroed, roll = deg2rad(G.cameraRoll_deg); end
    cr = cos(roll);  sr = sin(roll);
    toPx = @(x, y) deal(G.pivot_px(1) + G.pxPerM*(cr*x - sr*y), ...
                        G.pivot_px(2) - G.pxPerM*(sr*x + cr*y));

    k0 = find(t >= o.Start, 1);
    k1 = find(t <= o.Stop, 1, 'last');
    if isempty(k0) || isempty(k1) || k1 < k0
        error('animateDP: nothing to play between %g s and %g s.', o.Start, o.Stop);
    end

    % ---- figure ------------------------------------------------------------
    fig = figure('Name', "Playback: " + b, 'Color', 'w', 'Position', [80 80 1200 560]);
    if hasVid
        vr.CurrentTime = (k0 - 1) / vr.FrameRate;      % frame k of the video = row k
        axV = subplot(1, 2, 1);
        hImg = image(axV, readFrame(vr));
        vr.CurrentTime = (k0 - 1) / vr.FrameRate;      % rewind: the loop reads frame k0 again
        axis(axV, 'image');  axis(axV, 'off');  hold(axV, 'on');
        hLinkV = plot(axV, NaN, NaN, '-', 'Color', 'w', 'LineWidth', 2);
        plot(axV, G.pivot_px(1), G.pivot_px(2), 'w+', 'MarkerSize', 12, 'LineWidth', 2);
        hRed = plot(axV, NaN, NaN, 'ro', 'MarkerSize', 11, 'LineWidth', 1.5);
        hGrn = plot(axV, NaN, NaN, 'go', 'MarkerSize', 11, 'LineWidth', 1.5);
        title(axV, 'Video: circles = tracked, white = fitted model');
        axW = subplot(1, 2, 2);
    else
        axW = axes(fig);
    end
    Lr = 1.1*(G.L1_m + G.L2_m);
    hold(axW, 'on');  grid(axW, 'on');  axis(axW, 'equal');
    xlim(axW, [-Lr Lr]);  ylim(axW, [-Lr Lr]);
    xlabel(axW, 'x [m]');  ylabel(axW, 'y [m]');
    plot(axW, 0, 0, 'k^', 'MarkerFaceColor', 'k', 'MarkerSize', 9);
    hTrail = plot(axW, NaN, NaN, '-', 'Color', [0.30 0.65 0.30], 'LineWidth', 1);
    hLink  = plot(axW, NaN, NaN, '-o', 'Color', [0.15 0.15 0.15], 'LineWidth', 3, ...
                  'MarkerFaceColor', 'w', 'MarkerSize', 7);
    hTitle = title(axW, '');

    exporting = strlength(string(o.Export)) > 0;
    if exporting
        % MPEG-4 is not available on Linux; fall back to Motion JPEG AVI.
        try
            vw = VideoWriter(char(o.Export), 'MPEG-4');
        catch
            [ep, en] = fileparts(string(o.Export));
            vw = VideoWriter(char(fullfile(ep, en + ".avi")), 'Motion JPEG AVI');
            fprintf('MPEG-4 is not available here; writing %s instead.\n', vw.Filename);
        end
        vw.FrameRate = max(1, min(60, o.Speed * (k1 - k0) / max(t(k1) - t(k0), eps)));
        open(vw);
    end

    % ---- play --------------------------------------------------------------
    wrapDeg = @(a) mod(rad2deg(a) + 180, 360) - 180;
    tic0 = tic;
    for k = k0:k1
        if ~isgraphics(fig), break; end

        if hasVid
            if hasFrame(vr), set(hImg, 'CData', readFrame(vr)); end
            [ex, ey] = toPx(x1(k), y1(k));
            [tx, ty] = toPx(x2(k), y2(k));
            set(hLinkV, 'XData', [G.pivot_px(1) ex tx], 'YData', [G.pivot_px(2) ey ty]);
            set(hRed, 'XData', Rw.redSticker_px(k,1), 'YData', Rw.redSticker_px(k,2));
            set(hGrn, 'XData', Rw.tipSticker_px(k,1), 'YData', Rw.tipSticker_px(k,2));
        end

        set(hLink, 'XData', [0 x1(k) x2(k)], 'YData', [0 y1(k) y2(k)]);
        tr = find(t >= t(k) - o.Trail & t <= t(k));
        set(hTrail, 'XData', x2(tr), 'YData', y2(tr));
        set(hTitle, 'String', sprintf(['t = %.2f s     \\theta_1 = %4.0f^\\circ' ...
                                       '     \\theta_2 = %4.0f^\\circ'], ...
                                      t(k), wrapDeg(th1(k)), wrapDeg(th2(k))));

        if exporting
            drawnow;
            try
                fr = getframe(fig);
            catch                                  % no display (e.g. a server)
                fr = im2frame(print(fig, '-RGBImage', '-r96'));
            end
            if k == k0
                szFrame = size(fr.cdata);
            elseif ~isequal(size(fr.cdata), szFrame)     % window resized: keep the size fixed
                c = zeros(szFrame, 'like', fr.cdata);
                m = min(size(fr.cdata), szFrame);
                c(1:m(1), 1:m(2), :) = fr.cdata(1:m(1), 1:m(2), :);
                fr.cdata = c;
            end
            writeVideo(vw, fr);
        else
            drawnow;
            wait = (t(k) - t(k0)) / o.Speed - toc(tic0);   % keep to the real clock
            if wait > 0, pause(wait); end
        end
    end

    if exporting
        close(vw);
        fprintf('Wrote %s\n', vw.Filename);
    end
end
