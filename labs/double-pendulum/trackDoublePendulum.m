%% trackDoublePendulum.m
% ========================================================================
%                    S E T U P   --   R E A D   F I R S T
% ========================================================================
%
% Companion files (optional; keep them in the same folder):
%   animateDP.m  plays a saved run back, over its recorded video
%   sysidDP.m    fits mass properties and bearing friction from saved runs
%                (needed only for instructor mode, CFG.instructorMode)
%
% 1. MATLAB VERSION
%    R2020b or newer. (AprilTag mode needs readAprilTag, R2020b+. Colour
%    tracking, the default, works further back.)
%
% 2. TOOLBOXES
%    REQUIRED
%      Image Processing Toolbox        regionprops, bwareaopen
%    ONE OF THESE, for the camera
%      Image Acquisition Toolbox       preferred: buffered capture with
%                                      hardware frame timestamps
%      MATLAB Support Package for USB Webcams   free fallback; timestamps
%                                      come from the CPU clock and jitter
%    OPTIONAL
%      Computer Vision Toolbox         only for CFG.detector = "apriltag"
%      Curve Fitting Toolbox           only for CFG.diffMethod = "spline"
%
%    Check what you have:   ver
%
% 3. HARDWARE SUPPORT PACKAGE  (the step people miss)
%    Image Acquisition Toolbox does NOT ship the camera adaptors. Without
%    the support package, imaqhwinfo returns an empty InstalledAdaptors
%    list and nothing works.
%
%    Home tab -> Add-Ons -> Get Hardware Support Packages, then install:
%        "Image Acquisition Toolbox Support Package for
%         OS Generic Video Interface"
%    This one package covers Windows (adaptor "winvideo"), macOS
%    ("macvideo") and Linux ("linuxvideo"). Restart MATLAB afterwards.
%
%    While you are there, also install the free
%        "MATLAB Support Package for USB Webcams"
%    so webcam() is available as a fallback path.
%
%    Verify:
%        imaqreset
%        imaqhwinfo                      % InstalledAdaptors must be non-empty
%        dev = imaqhwinfo('macvideo')    % or 'winvideo'
%        {dev.DeviceInfo.DeviceName}     % find your camera's name
%        dev.DeviceInfo(2).SupportedFormats'   % exact format strings
%
% 4. CAMERA PERMISSION
%
%    macOS
%      System Settings -> Privacy & Security -> Camera. MATLAB must be
%      listed AND enabled. If it is not listed at all, quit MATLAB fully
%      (Cmd-Q, not just closing the window), reopen, and run webcam(1)
%      once -- that reliably raises the OS prompt. After changing the
%      setting you MUST quit and reopen MATLAB: the permission is read at
%      process launch.
%
%      macOS returns solid BLACK frames instead of an error when access is
%      denied, so "the image is black" usually means permission, not
%      exposure.
%
%      macOS also only delivers frames while the video stream is RUNNING.
%      This script opens a preview window and keeps it open for the whole
%      session. DO NOT CLOSE IT -- drag it aside. Closing it stops the
%      stream and every later frame comes back black.
%
%      If an iPhone is nearby it may appear as a Continuity Camera and
%      shift the device indices. This script selects the camera by NAME
%      (CFG.camName) rather than index for that reason. To stop it
%      appearing at all: on the iPhone, Settings -> General -> AirPlay &
%      Continuity -> Continuity Camera -> off.
%
%    Windows
%      Settings -> Privacy & security -> Camera. Turn on "Camera access"
%      AND "Let desktop apps access your camera" -- the second switch is
%      the one that governs MATLAB, and it is easy to miss.
%      Also close Teams, Zoom, Skype and any browser tab holding the
%      camera: Windows will not share a webcam between applications, and
%      videoinput fails with a device-busy error.
%
%    Both
%      If the script dies partway through, the device stays locked. Run
%          imaqreset
%      before trying again.
%
% 5. TELL THE SCRIPT WHICH CAMERA
%    Set CFG.camName to a distinctive substring of the device name, and
%    CFG.camFormat to an exact string from SupportedFormats. Format naming
%    differs by platform:
%        macOS    "YCbCr422_960x540"
%        Windows  "MJPG_1280x720" or "YUY2_640x480"
%    Leave CFG.camFormat = "" to accept the device default.
%
% 6. THINGS THAT WASTE A LAB SESSION
%
%    DESKTOP MATLAB ONLY. MATLAB Online and MATLAB Mobile cannot reach a
%    USB camera: the code runs on a server somewhere else. If you only have
%    MATLAB Online, you cannot do the capture half of this lab.
%
%    TYPE YOUR ANSWERS IN THE COMMAND WINDOW. The script asks questions
%    (reuse calibration? continue? which threshold?). If your cursor is in
%    the Editor, your keystrokes go into the source file and the script
%    just sits there looking frozen. Click the Command Window first. The
%    same applies to the "press any key" prompts.
%
%    WATCH WHERE IT SAVES. Output goes to the CURRENT FOLDER, which is not
%    necessarily where this file lives. The script prints the folder at
%    startup and again when it writes. Before you run, cd to wherever you
%    want your data.
%
%    DO NOT CLOSE THE PREVIEW WINDOW mid-run (see the macOS note below),
%    and do not close the figures while the script is still working.
%
%    THE SCRIPT STARTS WITH close all, so any figures you still care about
%    from a previous run are gone. Save them first.
%
%    ONE GROUP'S CALIBRATION IS NOT ANOTHER'S. dp_cal.mat holds the marker
%    colours sampled under your lighting. If you are on a shared machine,
%    or the lighting changed, answer "n" when asked to reuse it.
%
% 7. LIGHT THE RIG
%    The single biggest quality factor. Auto-exposure picks a short shutter
%    only when the scene is bright, and a short shutter is what stops the
%    fast-moving tip marker from smearing. Two desk lamps aimed at (or
%    better, bounced off a wall toward) the pendulum is usually enough.
%    Avoid pointing lights straight at glossy markers: you trade blur for
%    specular highlights, which pull the centroid off-centre.
%
% ========================================================================
%
% WHAT THIS DOES
% Tracks a double pendulum from video, recovers the link geometry FROM THE
% TRACKED CURVES, and outputs positions, velocities, joint angles and
% angular rates.
%
% WHY THE GEOMETRY CAN BE RECOVERED, AND WHERE IT CANNOT
%   Everything the camera gives you is in pixels, and a pixel has no
%   physical size. So the tracked curves determine:
%     - the PIVOT, because link 1 is rigid: the elbow marker is constrained
%       to a circle, and the centre of that circle is the pivot.
%     - L1 in pixels, as the radius of that circle.
%     - L2 in pixels, as the (constant) elbow-to-tip distance.
%     - the RATIO L2/L1, dimensionless and exact up to noise.
%
%   What they CANNOT give you is meters. Scale the whole image by any
%   factor and every trajectory, angle and dimensionless group is
%   unchanged. You need exactly one dimensional anchor -- CFG.scaleMode:
%     "drop"  Toss a marker through frame and fit a parabola to its pixel
%             trajectory. The fitted vertical acceleration is g in px/s^2;
%             dividing by 9.81 gives px/m. Gravity is the ruler.
%     "known" Enter one measured length (CFG.L1_ref_m).
%     "none"  Pixels and ratios only.
%
% MARKER LAYOUT
%   Marker A -> the ELBOW (joint between link 1 and link 2), red
%   Marker B -> the TIP   (free end of link 2), green
%   The pivot is NOT marked. It is fitted.
%
% HOW THE TIP IS SEARCHED FOR, AND WHY
%   The elbow moves slowly and is found in essentially every frame. The tip
%   is the fastest point and is the one that drops out. So the tip is NOT
%   searched near where the tip last was -- during a dropout that location
%   goes stale immediately and the window ends up pointing at empty bench,
%   turning a two-frame blur into a twenty-frame loss. Instead it is
%   searched in a disk centred on the CURRENT elbow, sized from the running
%   estimate of L2. The rigid link guarantees the tip is in there.
%
% MOTION BLUR: DROPOUTS ARE THE OBVIOUS COST, BIAS IS THE SUBTLE ONE
%   During one exposure the tip sweeps a streak of length roughly
%   (tip speed) x (shutter time). At omega_2 = 30 rad/s with L2 = 94 px
%   that is ~2800 px/s, which at 1/60 s is ~47 px -- half the link.
%     1. The streak is dimmer and less saturated than the resting dot, so a
%        threshold tuned on the still rig rejects it. That is a DROPOUT.
%     2. When the threshold keeps only the brightest PART of the streak,
%        the centroid of that part is not the centroid of the streak. The
%        reported position is pulled along the direction of travel by an
%        amount that depends on speed. That is a BIAS, invisible in the
%        detection rate, and it shows up as a rigid-link residual that
%        oscillates at the link's rotation rate instead of looking like
%        noise.
%   Do NOT respond to either by loosening the thresholds a long way. Below
%   about 0.1 saturation, grey background pixels with noisy hue start to
%   pass the mask, and when the real dot is faint the tracker can latch
%   onto background or merge with it. A missed frame is honest -- it
%   becomes NaN and gets bridged or skipped. A wrong position is not. The
%   real fix for blur is a shorter shutter, i.e. more light. Section 9b
%   and the "tip seen from link 1" plot show which problem you have.
%
% SIGN AND FRAME CONVENTIONS (state these in your report)
%   World frame: x right, y UP, origin at the fitted pivot. Image rows
%                increase downward, so the code flips y.
%   theta1 = angle of link 1 from the DOWNWARD vertical, positive when the
%            elbow swings toward +x.
%   theta2 = ABSOLUTE angle of link 2, same convention. The RELATIVE angle
%            (theta2 - theta1) is also reported.
%   Angles are unwrapped.
%
% RUN IN A FRESH WORKSPACE. The script does not clear variables, because
% MATLAB restricts clear() in scripts that define local functions.
% ------------------------------------------------------------------------

close all; clc;

%% ========================= USER SETTINGS ===============================

CFG.source      = "camera";     % "camera" or "videofile"
CFG.videoFile   = "run01.mp4";

CFG.camMode     = "iat";        % "iat" or "webcam"
CFG.resetOnStart = true;        % release a camera left locked by a previous
                                % crashed run (runs imaqreset). Turn off only
                                % if you are deliberately holding another
                                % videoinput object in the same session.
CFG.camName     = "C270";       % substring of the device name
CFG.camFormat   = "";           % "" = the camera's default format, which
                                % works on macOS and Windows alike. Set an
                                % exact SupportedFormats string only if you
                                % need a specific resolution -- and note
                                % those strings differ by platform, so a
                                % value that works on a Mac will not work
                                % on Windows. A format this camera does not
                                % offer is now a warning, not a crash.
CFG.camDevice   = 1;            % webcam mode only
CFG.resolution  = "640x480";    % webcam mode only

CFG.duration    = 60;           % [s] length of the pendulum run. 60 s lets
                                %     it wind down, which the friction fit needs
                                %     (the run lasts ~72 s at 25 fps; video ~160 MB)
CFG.targetFPS   = 30;
CFG.countdown   = 5;            % [s] audible countdown (0 = off)

CFG.detector    = "color";      % "color" or "apriltag"
CFG.tagFamily   = "tag36h11";
CFG.tagIdElbow  = 0;
CFG.tagIdTip    = 1;

% --- How pixels become meters ------------------------------------------
CFG.scaleMode   = "known";      % "drop" | "known" | "none"
CFG.dropDur     = 4;
CFG.g           = 9.81;
CFG.L1_ref_m    = 0.15875;      % SCALE ANCHOR when scaleMode=="known".
                                % 6.25 in, pivot bolt centre to elbow bolt
                                % centre, as built. Bolt-to-bolt is the right
                                % definition ONLY because section 5b finds the
                                % elbow axis; if that fit is not applied the
                                % script warns, since the fitted L1 would then
                                % be pivot-to-red-sticker instead.
CFG.L2_ref_m    = NaN;          % cross-check only, never used for scale.
                                % Elbow bolt centre to GREEN STICKER centre
                                % (that is what the script measures). NaN
                                % skips the comparison.

% --- Detection tuning, marker A (elbow / red) --------------------------
CFG.hueTol      = 0.06;         % hue half-width, 0..1 scale (~22 deg)
CFG.satMin      = 0.40;
CFG.valMin      = 0.20;
CFG.minBlobPx   = 100;          % the elbow blob is several hundred px at
                                % rest and barely blurs, so a high floor
                                % costs nothing and rejects speckle

% --- Detection tuning, marker B (tip / green) overrides ----------------
% NaN means "use the marker A value".
%
% Looser than the elbow, because blur desaturates the fast tip -- but NOT
% too loose. At 0.12 a test run tracked the tip at 98% with no error
% beyond geometry. At 0.05 the same rig picked up ~29 px RMS of
% speed-dependent error from grey background leaking into the mask. Keep
% these at or above about 0.10.
%
% Do NOT copy the elbow's minBlobPx here without checking. The tip blob
% SHRINKS under blur, so a high floor rejects exactly the frames you care
% about. Section 9b prints the tip blob-area percentiles for your run.
CFG.hueTolB     = NaN;
CFG.satMinB     = 0.12;
CFG.valMinB     = 0.12;
CFG.minBlobPxB  = 25;

% --- Search gating ------------------------------------------------------
CFG.gateRadius       = 120;     % [px] elbow search window around last elbow
CFG.tipGateFromElbow = true;    % search the tip near the CURRENT elbow
CFG.tipGateSlack     = 1.45;    % tip search radius = tipGateSlack * L2est
CFG.gateFallback     = false;   % gate empty -> search whole frame?

% --- Rigid-link outlier rejection for the tip --------------------------
% Link 2 is rigid, so a detection whose elbow-to-tip distance is far from
% the median is wrong. This removes bad detections. It does NOT remove blur
% bias: that is a smooth speed-dependent shift, not a set of outliers, and
% trimming it would just delete the fast-motion frames. 0 = off.
CFG.trimL2Sigma = 0;

% --- Missed tip frames: keep, diagnose, click ---------------------------
% Every frame where the tip was missed is kept as a crop around the elbow
% (~0.5 MB each), up to keepMisses. After recording you can click the tip
% on each one by hand -- or skip it if it genuinely is not visible -- and
% a sample of them feeds the miss diagnosis.
CFG.keepMisses  = 80;           % crops stored (0 = none)
CFG.clickMisses = true;         % offer to click the missed frames
CFG.debugMisses = 12;           % how many the miss diagnosis shows (0 = off)

% --- Smoothing and differentiation --------------------------------------
% "localpoly" (default): Savitzky-Golay style local polynomial fit. A
%   FILTER with an explicit bias/variance knob (halfWin), using the actual
%   timestamps rather than assuming uniform sampling. Local, so a bad patch
%   of data only corrupts its own neighbourhood. No extra toolbox.
% "spline": penalised smoothing spline (csaps) with analytic derivatives.
%   Handles non-uniform sampling and gaps natively and the smoothing
%   parameter is cleaner than a window length, but needs Curve Fitting
%   Toolbox and, being global, spreads a local defect mildly across the
%   whole record.
CFG.diffMethod  = "localpoly";  % "localpoly" | "spline"
CFG.halfWin     = 2;            % localpoly: samples each side of centre.
                                % 2 = a 5-frame window. On a tested run at
                                % 25 fps, 4 smoothed away real motion (8 px
                                % elbow, 15 px tip off what the camera saw);
                                % 2 brought both down to about the tracking
                                % noise (1.6 px, 6 px). Longer windows trade
                                % noise for lag -- the halfWin sweep shows it.
CFG.polyOrder   = 2;            % localpoly: local polynomial order
CFG.splineP     = [];           % spline: smoothing param in [0,1].
                                % [] lets csaps choose. Closer to 1 follows
                                % the data, closer to 0 is stiffer.
CFG.maxGap_s    = 0.05;         % dropouts longer than this stay NaN
CFG.kinematicRecon = true;      % positions and velocities from the smoothed
                                % ANGLES through the rigid-link geometry,
                                % rather than smoothing x and y directly.
                                % Direct smoothing flattens fast spins of
                                % link 2 (see section 7). Leave this on.
CFG.retime      = true;         % rebuild the time base from the camera's
                                % frame clock (see section 4). The driver's
                                % timestamps drift ~1 ms per frame and then
                                % jump back a whole frame; the frames
                                % themselves arrive on a steady clock.
CFG.maxRate     = 80;           % [rad/s] cap on the rate used to predict
                                % across dropouts when unwrapping angles

% --- Geometry fitting ---------------------------------------------------
CFG.circleRefine     = true;
CFG.trimSigma        = 3;       % elbow circle-fit outlier cut (0 = off)
CFG.elbowDropPx      = 15;      % [px] drop a red detection from the DATA only
                                %   if it is this far off the circle; points
                                %   only a few px off (camera tilt shows at the
                                %   top of the swing) leave the fit but stay

% The red marker is a sticker beside the elbow bolt, not concentric with
% it. Using the marker as the joint makes the measured elbow-to-tip
% distance oscillate at the relative joint angle, and puts a
% configuration-dependent error into theta2. This fits where the elbow
% AXIS actually is (see section 5b) and uses that instead. It needs link 2
% to rotate well relative to link 1, and it checks that before trusting
% the result, so leaving it on is safe.
CFG.fitElbowOffset   = true;
CFG.minRelSweepDeg   = 90;      % relative sweep needed to identify it
CFG.dropOffRingTip   = true;    % tip detections far off the ring (below)
                                % violate the rigid link and become NaN:
                                % a gap is better than a wrong point.
CFG.tipDropPx        = 15;      % [px] how far off the ring that is. Points
                                %   a few px off (the camera's tilt makes
                                %   the ring slightly out of round) leave
                                %   the ring fit but stay in the data
CFG.tipJumpGateDeg  = 50;       % [deg] tip detections this far from where
                                % steady rotation predicts -- looking both
                                % forward AND backward in time -- become
                                % NaN (section 7). 0 = off. On two runs
                                % released from rest, 45-70 deg gave the
                                % same result; 40 started rejecting good
                                % frames.

% --- Zero the angles on a hanging rest position ------------------------
% Record the pendulum hanging dead still before releasing it. At rest both
% links lie along gravity, so whatever the angles read there is error, and
% it splits into two parts worth separating:
%
%   theta1 at rest  = CAMERA ROLL. Rotation of the camera about its own
%                     optical axis, which tilts the horizon. Corrected by
%                     rotating the world frame, which also puts y back
%                     along true gravity -- it has to, because potential
%                     energy is computed from y.
%   theta2 - theta1 = the green sticker's fixed angular offset on link 2,
%                     since it is not exactly on the link's centreline.
%
% Both are constants, so angular RATES never needed this. It matters when
% you compare measured angles against a simulation.
%
% This does NOT correct out-of-plane tilt (foreshortening) -- that is a
% different error and CFG.rectifyTilt handles it.
CFG.zeroAtRest  = true;
CFG.restDur     = 3;            % [s] recording of the pendulum at rest
CFG.restMovePx  = 2.0;          % [px] above this it was not actually still
CFG.maxRollDeg  = 10;           % [deg] larger "camera roll" is not believed:
CFG.maxTipOffDeg = 15;          % [deg] same for the tip sticker offset. Both
                                % mean the camera moved after the rest
                                % recording, or the pendulum was not hanging.
CFG.minArcDeg        = 40;
CFG.rectifyTilt      = false;
CFG.minEllipseArcDeg = 120;

% --- Instructor mode ----------------------------------------------------
CFG.instructorMode = false;     % fit mass properties + bearing friction (section 10)
% Section 10 calls sysidDP.m, which must sit next to this script. The same
% fit can be rerun later on saved runs without the camera: see
% "help sysidDP". Friction model: viscous at each bearing.
% Weigh each link with everything that turns with it, and find where it
% balances on a pencil. With both links measured the results are in kg,
% kg*m^2 and N*m*s and the fit is tighter; with link 2 only, still
% physical units; with neither, relative. NaN = not measured. The
% friction fit needs a long run that winds down (CFG.duration, 60 s).
CFG.m1_kg       = NaN;          % [kg] link 1
CFG.d1_m        = NaN;          % [m]  pivot axis to link 1's balance point
CFG.m2_kg       = NaN;          % [kg] link 2
CFG.d2_m        = NaN;          % [m]  elbow axis to link 2's balance point
CFG.idWindow_s  = 1.0;          % [s] windows for the inertia fit
CFG.fricWindow_s = 5.0;         % [s] windows for the friction fit

% --- Output ------------------------------------------------------------
% stampOutput appends a date and time to the file names, so a second run
% cannot silently overwrite the first. In a lab where several groups use
% one machine, or where you take three runs and only later work out which
% was good, overwriting is the expensive mistake. Set it false only if you
% specifically want a fixed file name.
CFG.outName     = "dp_run";
CFG.stampOutput = true;
% saveVideo records the run itself as <run name>_video.mp4, one video
% frame per data row, for playback with animateDP.m or re-tracking later.
% If MPEG-4 is not available it falls back to Motion JPEG AVI, which is
% several times larger. Check the file size after your first run.
CFG.saveVideo    = true;
CFG.videoProfile = "MPEG-4";
CFG.saveCal     = true;
CFG.calFile     = "dp_cal.mat";

% --- Settings validation ------------------------------------------------
if ~ismember(CFG.scaleMode, ["drop" "known" "none"])
    error('CFG.scaleMode must be "drop", "known", or "none". Got "%s".', CFG.scaleMode);
end
if ~ismember(CFG.source, ["camera" "videofile"])
    error('CFG.source must be "camera" or "videofile". Got "%s".', CFG.source);
end
if ~ismember(CFG.detector, ["color" "apriltag"])
    error('CFG.detector must be "color" or "apriltag". Got "%s".', CFG.detector);
end
if ~ismember(CFG.diffMethod, ["localpoly" "spline"])
    error('CFG.diffMethod must be "localpoly" or "spline". Got "%s".', CFG.diffMethod);
end
if CFG.diffMethod == "spline" && ~license('test','curve_fitting_toolbox')
    warning('Curve Fitting Toolbox not available. Falling back to localpoly.');
    CFG.diffMethod = "localpoly";
end

%% ===================== 0. WHERE ARE WE WRITING? ========================
% Everything this script saves lands in the CURRENT FOLDER, not next to the
% script. Print it, because "I ran it but there is no csv" is almost always
% someone looking in the wrong folder.

if CFG.stampOutput
    runName = CFG.outName + "_" + string(datetime('now','Format','yyyyMMdd_HHmm'));
else
    runName = CFG.outName;
end
fprintf('Working folder : %s\n', pwd);
fprintf('Will write     : %s.csv and %s.mat\n', runName, runName);

if ~CFG.stampOutput && isfile(runName + ".csv")
    fprintf(['\nWARNING: %s.csv already exists and WILL BE OVERWRITTEN.\n' ...
             'Rename it, or set CFG.stampOutput = true.\n'], runName);
    if ~strcmpi(input('Continue anyway? [y/n]: ','s'), 'y')
        error('Stopped to protect the existing output file.');
    end
end

%% ===================== 1. OPEN THE IMAGE SOURCE ========================

assertToolbox('image_toolbox', 'Image Processing Toolbox');
src = openSource(CFG);
firstFrame = grabOne(src);
fprintf('Frame size: %d x %d\n', size(firstFrame,2), size(firstFrame,1));

%% ===================== 2. MARKER APPEARANCE ============================

cal = struct();
useOld = false;
if CFG.saveCal && isfile(CFG.calFile)
    % Say WHOSE calibration this is and how old. A saved file in a shared
    % folder may belong to another group, with their markers and their
    % lighting, and answering "y" out of habit poisons the whole run while
    % looking like it worked.
    d = dir(CFG.calFile);
    S = load(CFG.calFile);
    ageMin = minutes(datetime('now') - datetime(d.datenum, 'ConvertFrom','datenum'));
    fprintf('\nFound %s, saved %.0f minutes ago', CFG.calFile, ageMin);
    if isfield(S.cal,'hueA')
        fprintf(' (elbow hue %.3f, tip hue %.3f)', S.cal.hueA, S.cal.hueB);
    end
    fprintf('.\n');
    if ageMin > 120
        fprintf(['It is over two hours old. If the lighting or the rig has ' ...
                 'changed since,\nor this is not your group''s file, ' ...
                 'answer n and re-pick the dots.\n']);
    end
    if strcmpi(input('Reuse it? [y/n]: ','s'), 'y')
        cal = S.cal; useOld = true;
    end
end

if ~useOld && CFG.detector == "color"
    % Grab a FRESH frame, not the one captured when the camera opened.
    % The preview window has been up since then, so the camera has almost
    % certainly been aimed and the lighting adjusted in the meantime -- and
    % the hue sampled here becomes the reference every mask in the run is
    % compared against. Sampling it from a stale frame is how you get a
    % calibration that does not match what you are about to record.
    fprintf(['\nUse the preview window to aim the camera and set the ' ...
             'lighting NOW.\n' ...
             'Both markers should be in frame, in focus, and lit the way ' ...
             'they will be\nduring the run. Press any key when ready...\n']);
    pause;
    calFrame = grabOne(src);
    [cal.hueA, cal.hueB] = sampleMarkerHues(calFrame);
    if CFG.saveCal, save(CFG.calFile, 'cal'); end
end

%% ===================== 2b. MASK CHECK (interactive) ====================

if CFG.detector == "color"
    fprintf(['\n--- MASK CHECK ---\n' ...
             'Each mask should show ONE clean blob and almost nothing else.\n' ...
             'Anything else in frame sharing a marker colour WILL be picked\n' ...
             'up eventually, so move it out of shot now.\n' ...
             'The tip thresholds are deliberately much looser than the\n' ...
             'elbow ones. A tip mask that looks noisy WHILE THE RIG IS\n' ...
             'STILL is usually the right trade.\n']);

    hMask = figure('Name','Mask check','Position',[100 100 1150 420]);
    while true
        cfgA = markerCfg(CFG, 'A');
        cfgB = markerCfg(CFG, 'B');
        prev = grabOne(src);
        mA = colorMask(prev, cal.hueA, cfgA);
        mB = colorMask(prev, cal.hueB, cfgB);
        cA = blobCentroid(mA);  cB = blobCentroid(mB);
        [nA, aA] = maskStats(mA);
        [nB, aB] = maskStats(mB);

        figure(hMask); clf;
        subplot(1,3,1); imshow(prev); title('frame'); hold on;
        if ~isempty(cA), plot(cA(1), cA(2), 'wo', 'MarkerSize', 16, 'LineWidth', 2); end
        if ~isempty(cB), plot(cB(1), cB(2), 'ws', 'MarkerSize', 16, 'LineWidth', 2); end
        subplot(1,3,2); imshow(mA);
        title(sprintf('elbow: %d blob(s), largest %d px', nA, aA));
        subplot(1,3,3); imshow(mB);
        title(sprintf('tip: %d blob(s), largest %d px', nB, aB));
        drawnow;

        fprintf('\n  elbow: %d blob(s), largest %d px%s\n', nA, aA, ...
                tern(nA==0, '   <-- NOT FOUND', ''));
        fprintf('  tip  : %d blob(s), largest %d px%s\n', nB, aB, ...
                tern(nB==0, '   <-- NOT FOUND', ''));
        fprintf('  elbow: hueTol %.3f satMin %.2f valMin %.2f minBlobPx %d\n', ...
                cfgA.hueTol, cfgA.satMin, cfgA.valMin, cfgA.minBlobPx);
        fprintf('  tip  : hueTol %.3f satMin %.2f valMin %.2f minBlobPx %d\n', ...
                cfgB.hueTol, cfgB.satMin, cfgB.valMin, cfgB.minBlobPx);
        if aA > 0 && cfgA.minBlobPx > 0.5*aA
            fprintf('  NOTE: elbow minBlobPx is over half the resting blob area.\n');
        end
        if aB > 0 && cfgB.minBlobPx > 0.5*aB
            fprintf(['  NOTE: tip minBlobPx is over half the resting blob area.\n' ...
                     '        The tip blob SHRINKS under blur, so this will\n' ...
                     '        reject the fast frames.\n']);
        end

        resp = lower(strtrim(input(['  [Enter]=look again  c=continue  ' ...
            't=elbow thresholds  b=tip thresholds  h=re-pick dots  q=quit: '], 's')));
        switch resp
            case ''
            case 'c'
                if nA == 0 || nB == 0
                    fprintf(['  A marker is not being found. Continuing ' ...
                             'will produce a useless run.\n']);
                    if ~strcmpi(input('  Continue regardless? [y/n]: ','s'), 'y')
                        continue
                    end
                end
                break
            case 't'
                fprintf('  Elbow thresholds. Enter a value or press Enter to keep.\n');
                CFG.hueTol    = askNum('hueTol    (0.01-0.20)', CFG.hueTol);
                CFG.satMin    = askNum('satMin    (0.10-0.90)', CFG.satMin);
                CFG.valMin    = askNum('valMin    (0.05-0.60)', CFG.valMin);
                CFG.minBlobPx = round(askNum('minBlobPx (px)  ', CFG.minBlobPx));
            case 'b'
                fprintf(['  Tip thresholds. Enter a value, or "n" to fall ' ...
                         'back to the elbow value.\n']);
                CFG.hueTolB    = askNumNaN('hueTolB    ', CFG.hueTolB,    CFG.hueTol);
                CFG.satMinB    = askNumNaN('satMinB    ', CFG.satMinB,    CFG.satMin);
                CFG.valMinB    = askNumNaN('valMinB    ', CFG.valMinB,    CFG.valMin);
                CFG.minBlobPxB = askNumNaN('minBlobPxB ', CFG.minBlobPxB, CFG.minBlobPx);
            case 'h'
                [cal.hueA, cal.hueB] = sampleMarkerHues(prev);
                if CFG.saveCal, save(CFG.calFile, 'cal'); end
            case 'q'
                closeSource(src);
                error('Stopped at the mask check.');
            otherwise
                fprintf('  Unrecognized option.\n');
        end
    end
    close(hMask);
end

%% ===================== 3. SCALE ANCHOR (drop test) =====================

pxPerM = NaN;

if CFG.scaleMode == "drop" && CFG.source == "camera"
    fprintf(['\n--- SCALE CALIBRATION ---\n' ...
             'Toss the red marker upward through the frame, once or twice.\n' ...
             'Tossing UP roughly doubles the time in frame versus a drop.\n' ...
             'Press any key to arm a %.0f s recording window...\n'], CFG.dropDur);
    pause;
    countdown(CFG.countdown);

    dcfg = CFG; dcfg.duration = CFG.dropDur;
    dcfg.gateRadius = Inf; dcfg.gateFallback = true; dcfg.debugMisses = 0;
    dcfg.keepMisses = 0;
    [td, pxd] = captureTrack(src, dcfg, cal, 'single');

    pxPerM = scaleFromDrop(td, pxd, CFG);
    closeSource(src); src = openSource(CFG);

elseif CFG.scaleMode == "known"
    fprintf('\nScale will be anchored to the entered L1 = %.4f m.\n', CFG.L1_ref_m);
else
    fprintf('\nNo scale anchor. Output will be in pixels and ratios.\n');
end

%% ===================== 3b. REST RECORDING ==============================
% Captured BEFORE the swing, but processed AFTER it: the zero angles have
% to be computed with the same elbow-axis correction as the run itself,
% and that correction is only identifiable once link 2 has rotated.

pxA0 = []; pxB0 = [];
fpsVideo = CFG.targetFPS;    % video frame rate label; measured below if possible

if CFG.zeroAtRest && CFG.source == "camera"
    fprintf(['\n--- REST RECORDING ---\n' ...
             'Let the pendulum hang straight down and come completely to\n' ...
             'rest. Nudge it and let it settle rather than holding it by\n' ...
             'hand -- a stiff joint can hold the link a little off ' ...
             'vertical,\nand so can your fingers.\n' ...
             'Press any key when it is hanging still...\n']);
    pause;
    countdown(min(CFG.countdown, 3));

    rcfg = CFG; rcfg.duration = CFG.restDur; rcfg.debugMisses = 0;
    rcfg.keepMisses = 0;
    [tRest, pxA0, pxB0] = captureTrack(src, rcfg, cal, 'double');

    % The camera's real frame rate, for labelling the run's video file.
    % (In dim light it runs below the requested rate.)
    if numel(tRest) >= 10
        [~, restPer] = retimeFrames(tRest);
        if isfinite(restPer) && restPer > 0
            fpsVideo = round(1/restPer, 2);
        end
    end

    mv = max([stdOmit(pxA0), stdOmit(pxB0)]);
    fprintf('Movement during the rest recording: %.2f px\n', mv);
    if mv > CFG.restMovePx
        fprintf(['It was still moving. The zero will be off by roughly ' ...
                 'that much.\nRe-run if you want a clean reference.\n']);
    end
end

%% ===================== 4. ACQUIRE THE PENDULUM RUN =====================

fprintf(['\n--- PENDULUM RUN ---\n' ...
         'Release the pendulum from a large initial angle so link 1 sweeps\n' ...
         'a wide arc. A short arc makes the pivot fit ill-conditioned.\n' ...
         'Press any key to arm the %.0f s recording...\n'], CFG.duration);
if CFG.source == "camera"
    pause;
    countdown(CFG.countdown);
end

% Record the run as a video too: frame k of the video is row k of the
% data, so animateDP.m can overlay the results on it.
vw = [];  videoName = "";
if CFG.saveVideo && CFG.source == "camera"
    [vw, videoName] = openRunVideo(runName, fpsVideo, CFG.videoProfile);
end

[t, pxA, pxB, dbg, shapeB] = captureTrack(src, CFG, cal, 'double', vw);
closeSource(src);
if ~isempty(vw)
    close(vw);
    fprintf('Video saved    : %s (%d frames, labelled %.2f fps)\n', ...
            videoName, vw.FrameCount, vw.FrameRate);
end

n = numel(t);
if n < 20
    error('Only %d frames captured. Check the camera and try again.', n);
end
dtv = diff(t);
fprintf('\nCaptured %d frames over %.2f s.\n', n, t(end));
fprintf('Driver timestamps: interval median %.1f ms, min %.1f ms, max %.1f ms\n', ...
        1000*median(dtv), 1000*min(dtv), 1000*max(dtv));

% ---- Rebuild the time base -----------------------------------------------
% The driver's timestamps are not the camera's clock. On a tested C270
% they drift about +1 ms per frame against it and then jump back a whole
% frame -- one interval stamped ~1 ms long -- every few dozen frames. RMS
% timing error was 11 ms and the worst 27 ms, two-thirds of a frame. The
% frames themselves are exposed on a steady clock, so: count frame slots,
% fit time = offset + period*slot, and use that. A busy computer can also
% stall delivery for a moment and then deliver the backlog in a burst,
% sometimes losing a frame; retimeFrames counts the lost frames from the
% clock on either side of the stall, and places them by the motion.
% Velocities divide by time, so a 2.5% rate error in the stamps is a 2.5%
% error in every velocity, plus a spike at every jump.
if CFG.retime
    [tFix, per, nGlitch, nDrop, maxErr, nStall, nAside] = retimeFrames(t, pxA, pxB);
    if isfinite(per) && maxErr < 1.5*per && nAside <= 0.05*n
        t = tFix;
        fprintf(['Retimed to the camera clock: %.2f fps, driver stamps were ' ...
                 'off by up to %.0f ms,\n  %d mis-stamped interval(s).\n'], ...
                 1/per, 1000*maxErr, nGlitch);
        if nStall > 0
            fprintf(['  %d delivery stall(s): %d frame(s) lost, %d late stamp(s) ' ...
                     'set aside. Stalls mean\n  the computer was busy; close ' ...
                     'other programs if there are many.\n'], nStall, nDrop, nAside);
        end
    elseif isfinite(per)
        fprintf(['NOT retimed: the stamps do not fit one steady clock (off by ' ...
                 '%.0f ms, %d of %d\n  set aside as late). Either the frame ' ...
                 'rate changed -- auto-exposure in dim\n  light: add light -- ' ...
                 'or the computer was too busy: close other programs.\n  ' ...
                 'Using the driver stamps; re-record.\n'], 1000*maxErr, nAside, n);
    end
end
fs = (n-1) / (t(end) - t(1));
fprintf('Frame rate used: %.2f fps\n', fs);
fprintf('Detection rate: elbow %.1f%%, tip %.1f%%\n', ...
    100*mean(isfinite(pxA(:,1))), 100*mean(isfinite(pxB(:,1))));

missB = ~isfinite(pxB(:,1));
if any(missB)
    d = diff([0; missB(:); 0]);
    runLen = find(d == -1) - find(d == 1);
    fprintf('Tip misses    : %d frames in %d runs, longest %d frames (%.3f s)\n', ...
            nnz(missB), numel(runLen), max(runLen), max(runLen)*median(dtv));
    if max(runLen) > 8
        fprintf(['                Runs longer than a few frames usually mean\n' ...
                 '                the search window lost the marker, not that\n' ...
                 '                the marker was invisible for that long.\n']);
    end
end

if mean(isfinite(pxA(:,1))) < 0.5
    error(['Elbow found in under half the frames. Nothing downstream will ' ...
           'be meaningful. Re-check the mask preview and the lighting.']);
end
if mean(isfinite(pxB(:,1))) < 0.8
    warning(['Tip found in under 80% of frames. Run the miss diagnosis ' ...
             'below to see which threshold is actually rejecting it.']);
end

%% ===================== 4b. MISS DIAGNOSIS ==============================
% Shows a sample of the missed frames and which threshold rejected each.
% For tuning; it changes no data.

if ~isempty(dbg) && CFG.debugMisses > 0
    pick = 1:numel(dbg);
    if numel(pick) > CFG.debugMisses
        pick = sort(randperm(numel(dbg), CFG.debugMisses));
    end
    fprintf('\n--- TIP MISS DIAGNOSIS (a sample of %d of the %d stored misses) ---\n', ...
            numel(pick), numel(dbg));
    if strcmpi(input('Inspect them now? [y/n]: ','s'), 'y')
        diagnoseMisses(dbg(pick), cal.hueB, markerCfg(CFG,'B'));
    end
end

%% ===================== 4c. CLICK THE MISSED TIP ========================
% Fill missed tip frames by hand. Each is shown zoomed in around the
% elbow, with the tip's position on the nearest frames before and after
% marked as a guide. Click the centre of the green dot -- or, if it is
% smeared, the middle of the smear, which is where it was mid-exposure.
% If it is genuinely not visible (hidden behind link 1, or blurred to
% nothing), skip it: a gap is honest, a guess is not.
%
% Clicked points are not trusted blindly. They go through the same ring
% fit as the tracked ones (section 5b), which throws out any that violate
% the rigid link -- so a careless click becomes a gap, not an error.

clickedB = false(n, 1);
if ~isempty(dbg) && CFG.clickMisses
    nNotKept = nnz(~isfinite(pxB(:,1))) - numel(dbg);
    fprintf('\n--- MISSED TIP FRAMES ---\n%d frame(s) where the tip was not found', ...
            numel(dbg));
    if nNotKept > 0
        fprintf(' that you can click\n(%d more were not stored; raise CFG.keepMisses to keep them)', ...
                nNotKept);
    end
    fprintf('.\n');
    if numel(dbg) > 40
        fprintf(['That is a lot. Clicking will work, but fixing the setup ' ...
                 '(light, thresholds)\nand re-recording is usually quicker.\n']);
    end
    if strcmpi(input('Click them now? [y/n]: ','s'), 'y')
        [pxB, clickedB] = clickMisses(dbg, pxB, cal.hueB, markerCfg(CFG,'B'));
    end
end

%% ===================== 5. GEOMETRY FROM THE CURVES =====================

if CFG.rectifyTilt
    try
        g = isfinite(pxA(:,1));
        [ectr, W, tiltDeg, axDeg, ab] = fitEllipseRectify(pxA(g,1), pxA(g,2));
        ang = unwrap(atan2(pxA(g,2)-ectr(2), pxA(g,1)-ectr(1)));
        if rad2deg(max(ang)-min(ang)) < CFG.minEllipseArcDeg
            warning('Arc too short for a trustworthy ellipse fit. Skipping rectification.');
        else
            fprintf('\n--- CAMERA TILT ---\n');
            fprintf('Ellipse axes    : %.1f / %.1f px\n', ab(1), ab(2));
            fprintf('Out-of-plane    : %.1f deg, tilt axis at %.0f deg in image\n', ...
                    tiltDeg, axDeg);
            fprintf('Foreshortening  : %.1f%%\n', 100*(1 - ab(2)/ab(1)));
            pxA = (W*(pxA - ectr)')' + ectr;
            pxB = (W*(pxB - ectr)')' + ectr;
        end
    catch ME
        warning('Ellipse rectification failed (%s). Continuing unrectified.', ME.message);
    end
end

pxA_raw = pxA;
good    = isfinite(pxA(:,1));
idxGood = find(good);
[pivot_px, L1_px, arcDeg, circResid, inl] = fitCircle( ...
    pxA(good,1), pxA(good,2), CFG.circleRefine, CFG.trimSigma);
rejIdx = idxGood(~inl);  % left out of the circle FIT only
R1mark_px = L1_px;      % pivot -> red STICKER; L1_px may become pivot -> bolt
% Only detections far off the circle are wrong (something else red).
% Points a few px off -- the camera's tilt flattens the top of the
% swing -- are real positions: they stay in the data.
devA    = abs(hypot(pxA(:,1) - pivot_px(1), pxA(:,2) - pivot_px(2)) - R1mark_px);
dropIdx = find(good & devA > CFG.elbowDropPx);

fprintf('\n--- GEOMETRY RECOVERED FROM THE DATA ---\n');
fprintf('Pivot (fitted)  : [%.1f, %.1f] px\n', pivot_px(1), pivot_px(2));
fprintf('Arc swept       : %.0f deg\n', arcDeg);
fprintf('L1              : %.2f px  (inlier residual %.2f px RMS)\n', L1_px, circResid);
fprintf('Left out of fit : %d of %d elbow detections (%.1f%%), up to %.1f px off\n', ...
        numel(rejIdx), nnz(good), 100*numel(rejIdx)/nnz(good), ...
        max([0; devA(setdiff(rejIdx, dropIdx))]));
fprintf('Dropped as wrong: %d (more than %g px off the circle)\n', ...
        numel(dropIdx), CFG.elbowDropPx);

if arcDeg < CFG.minArcDeg
    warning(['Link 1 only swept %.0f deg. Fitting a circle centre to a ' ...
             'short arc is badly conditioned.'], arcDeg);
end

%% ---- 5b. WHERE IS THE ELBOW AXIS, REALLY? -----------------------------
% The red marker sits ON link 1 but is NOT concentric with the elbow
% bearing -- there is a bolt head in the way, so the sticker goes beside
% it. That matters more than it looks.
%
% Call the elbow bearing axis E, the red marker A, the green marker B.
% A is rigid on link 1; B is rigid on link 2. If A sat at E, then |B - A|
% would be a rigid-body distance and constant. With A offset from E by a
% distance a, and b = |B - E|,
%
%     |B - A|^2 = a^2 + b^2 - 2*a*b*cos(phi),   phi = (theta2 - theta1) + c
%
% so the measured elbow-to-tip distance OSCILLATES at the relative joint
% angle, between |b-a| and b+a. That is not tracking error. The quantity
% is genuinely not constant, and using A as the elbow also throws
% theta2 off by a configuration-dependent amount -- up to about
% a/L2 radians, which is degrees, not arcminutes.
%
% The fix: find E. Both A and E are rigid on link 1, so the vector from A
% to E is CONSTANT in link 1's body frame. Writing u for the unit vector
% pivot->A and nrm for its perpendicular, both of which rotate with the
% link,
%
%     E_i = A_i + du*u_i + dn*nrm_i
%
% with du and dn two constants -- recovered from the data, below. It
% needs the relative joint angle to sweep: if link 2 barely moves
% relative to link 1, the axis cannot be located, so the sweep is checked
% before the result is trusted.
%
% Fitting beats measuring with calipers: it finds the sticker's optical
% centroid rather than where you think its centre is, and it re-does
% itself for every kit.
%

% HOW IT IS FOUND: look at the tip FROM LINK 1. Express the tip's
% position relative to the red marker in link 1's own body frame -- u
% along pivot->marker, nrm perpendicular, both rotating with the link:
%
%     bodyB_i = [ (B_i - A_i) . u_i ,  (B_i - A_i) . nrm_i ]
%
% Seen from link 1 the elbow axis is a FIXED point and the tip swings
% round it at constant radius, so bodyB traces a circle. Its CENTRE is
% the elbow axis (as an offset from the red marker) and its RADIUS is
% the elbow-axis-to-tip-marker distance. That is the same robust circle
% fit already used to find the pivot -- including its outlier rejection,
% which matters because a blurred or misdetected tip lands OFF the ring.
%
% Accepted on identifiability (enough arc) and plausibility -- NOT on
% "did it remove most of the scatter". The geometric offset is one error
% source among several; blur or a leaky mask can still dominate the
% total, and the geometric correction is right regardless.

pxE = pxA;                      % default: assume the marker IS the elbow
elbowOff = [0 0]; offOK = false;
bodyB = []; ringG = []; ringInl = []; ringR = NaN; ringArc = 0; ringResid = NaN;
ringCtr = [NaN NaN]; nOffRing = 0; dropB = [];

if CFG.fitElbowOffset
    v   = pxA - pivot_px;
    r1  = hypot(v(:,1), v(:,2));
    u   = v ./ r1;
    nr  = [-u(:,2), u(:,1)];
    w   = pxB - pxA;
    bodyB = [sum(w.*u, 2), sum(w.*nr, 2)];

    ringG = all(isfinite(bodyB), 2);
    ringG(rejIdx) = false;          % elbow outliers have no valid frame

    fprintf('\n--- ELBOW AXIS (tip seen from link 1) ---\n');
    if nnz(ringG) < 50
        fprintf(['Too few frames with both markers (%d). Using the red ' ...
                 'marker as the elbow.\n'], nnz(ringG));
    else
        [ctrB, ringR, ringArc, ringResid, ringInl] = fitCircle( ...
            bodyB(ringG,1), bodyB(ringG,2), CFG.circleRefine, CFG.trimSigma);
        ringCtr = ctrB(:)';

        % Before / after scatter over the same frames, for information.
        sdBefore = std(hypot(bodyB(ringG,1), bodyB(ringG,2)));
        sdAfter  = std(hypot(bodyB(ringG,1)-ctrB(1), bodyB(ringG,2)-ctrB(2)));

        fprintf('Arc covered (relative rotation)  : %.0f deg\n', ringArc);
        fprintf('Elbow axis, from red sticker     : %.1f px along, %.1f px across\n', ...
                ctrB(1), ctrB(2));
        fprintf('Elbow axis -> tip sticker        : %.1f px\n', ringR);
        fprintf('Ring thickness (inliers)         : %.2f px RMS\n', ringResid);
        fprintf('|B - elbow| scatter, all frames  : %.2f px -> %.2f px\n', ...
                sdBefore, sdAfter);

        plausible = norm(ctrB) < 0.5*median(r1(ringG)) && ringR > norm(ctrB);
        if ringArc < CFG.minRelSweepDeg
            fprintf(['Not applied: link 2 only turned %.0f deg relative to ' ...
                     'link 1 (need %.0f).\nWithout that rotation the ' ...
                     'elbow axis cannot be located.\n'], ...
                     ringArc, CFG.minRelSweepDeg);
        elseif ~plausible
            fprintf(['Not applied: the fitted axis is implausibly far from ' ...
                     'the red sticker\n(%.1f px). Check the "tip seen from ' ...
                     'link 1" plot.\n'], norm(ctrB));
        else
            offOK    = true;
            elbowOff = ctrB(:)';
            pxE      = pxA + elbowOff(1)*u + elbowOff(2)*nr;
            fprintf(['Applied. Angles and lengths below use the elbow ' ...
                     'AXIS, not the sticker.\n']);

            % Tip detections the ring fit left out sit more than
            % trimSigma robust sigmas off the ring. Far off (more than
            % CFG.tipDropPx) they are wrong: blurred streaks, or the mask
            % grabbing something else, and a gap beats a wrong point. A
            % few px off they are real: the camera's tilt makes the ring
            % slightly out of round, so they stay.
            idxRing  = find(ringG);
            offRing  = idxRing(~ringInl);
            nOffRing = numel(offRing);
            devB     = abs(hypot(bodyB(offRing,1) - ringCtr(1), ...
                                 bodyB(offRing,2) - ringCtr(2)) - ringR);
            dropB    = offRing(devB > CFG.tipDropPx);
            fprintf('Tip detections off the ring      : %d of %d (%.1f%%), left out of the ring fit\n', ...
                    nOffRing, nnz(ringG), 100*nOffRing/nnz(ringG));
            if CFG.dropOffRingTip && ~isempty(dropB)
                pxB(dropB,:) = NaN;
            else
                dropB = [];
            end
            fprintf('  -> %d more than %g px off removed (gaps); %d kept\n', ...
                    numel(dropB), CFG.tipDropPx, nOffRing - numel(dropB));
            if numel(dropB) > 0.10*nnz(ringG)
                fprintf(['  Over 10%% of tip detections are far off the ring. ' ...
                         'That is not geometry.\n  In the "tip seen from ' ...
                         'link 1" plot: a THICK ring is blur (add light);\n' ...
                         '  points SCATTERED off it mean the mask is ' ...
                         'grabbing background\n  (raise satMinB / ' ...
                         'valMinB).\n']);
            end
        end
    end
end

% The scale anchor and the fitted L1 must measure the same thing.
if ~offOK && CFG.scaleMode == "known"
    fprintf(['\nWARNING: the elbow axis was NOT located, so the fitted L1 ' ...
             'is pivot to RED\nSTICKER, not pivot to elbow bolt. ' ...
             'CFG.L1_ref_m (%.4f m) is bolt to bolt,\nso every length, ' ...
             'velocity and energy below is scaled wrong by the ratio\n' ...
             'of the two. Fix: a run where link 2 spins well relative ' ...
             'to link 1.\n'], CFG.L1_ref_m);
end

% L1 is now pivot to ELBOW AXIS -- bearing to bearing, which is what you
% measure with calipers. Constant by construction, so take it once.
if offOK
    dE    = pxE - pivot_px;
    L1_px = median(hypot(dE(:,1), dE(:,2)), 'omitnan');
end

%% ---- 5c. ZERO FROM THE REST RECORDING ---------------------------------
% Apply the same elbow-axis correction to the rest frames, then read off
% the two constant errors. theta1 at rest is camera roll; theta2 minus
% theta1 is the tip sticker's angular offset on link 2.

rollRad = 0; tipOffRad = 0; haveZero = false;

if ~isempty(pxA0) && any(isfinite(pxA0(:,1)))
    pxE0 = pxA0;
    if offOK
        v0  = pxA0 - pivot_px;
        r10 = hypot(v0(:,1), v0(:,2));
        u0  = v0 ./ r10;
        n0  = [-u0(:,2), u0(:,1)];
        pxE0 = pxA0 + elbowOff(1)*u0 + elbowOff(2)*n0;
    end

    % Same convention as section 7: x right, y UP, theta from the
    % downward vertical, positive toward +x.
    ex0 =  pxE0(:,1) - pivot_px(1);
    ey0 = -pxE0(:,2) + pivot_px(2);
    bx0 =  pxB0(:,1) - pivot_px(1);
    by0 = -pxB0(:,2) + pivot_px(2);

    th1_0 = median(atan2(ex0,        -ey0        ), 'omitnan');
    th2_0 = median(atan2(bx0 - ex0, -(by0 - ey0) ), 'omitnan');

    % Sanity check before applying. A camera on a clamp is not rolled
    % tens of degrees, a sticker is not stuck tens of degrees off its
    % link, and if the camera stayed put the red sticker at rest lies on
    % the circle it traced during the run. Failing any of these means the
    % rest recording does not match the run, and applying it would rotate
    % every output angle and position by the error.
    rRest  = median(hypot(pxA0(:,1) - pivot_px(1), pxA0(:,2) - pivot_px(2)), 'omitnan');
    offCir = abs(rRest - R1mark_px);
    if isfinite(th1_0) && isfinite(th2_0) && ...
       (abs(rad2deg(th1_0)) > CFG.maxRollDeg || ...
        abs(rad2deg(th2_0 - th1_0)) > CFG.maxTipOffDeg || offCir > 5)
        fprintf(['\n--- ZERO FROM REST: NOT APPLIED ---\n' ...
                 'The rest recording gives camera roll %+.1f deg and tip ' ...
                 'sticker offset %+.1f deg,\nand puts the red sticker ' ...
                 '%.1f px off the circle it traced during the run.\n' ...
                 'That does not fit a pendulum hanging still in front of ' ...
                 'the same camera: the camera\nprobably moved after the ' ...
                 'rest recording, or the pendulum was not hanging straight ' ...
                 'down.\nAngles below are measured from the IMAGE ' ...
                 'vertical instead. For a clean zero, do not\ntouch the ' ...
                 'camera between the rest recording and the run.\n'], ...
                 rad2deg(th1_0), rad2deg(th2_0 - th1_0), offCir);
    elseif isfinite(th1_0) && isfinite(th2_0)
        rollRad   = th1_0;
        tipOffRad = th2_0 - th1_0;
        haveZero  = true;

        fprintf('\n--- ZERO FROM REST ---\n');
        fprintf('Camera roll                 : %+.2f deg\n', rad2deg(rollRad));
        fprintf('Tip sticker angular offset  : %+.2f deg\n', rad2deg(tipOffRad));
        if abs(rad2deg(rollRad)) > 3
            fprintf(['The camera is more than 3 deg off level. It is ' ...
                     'corrected below, but\nlevelling it would also ' ...
                     'reduce out-of-plane tilt, which is NOT corrected\n' ...
                     'unless you set CFG.rectifyTilt = true.\n']);
        end
    end
end

r2_px  = hypot(pxB(:,1)-pxE(:,1), pxB(:,2)-pxE(:,2));
L2_px  = median(r2_px, 'omitnan');
L2_sd  = std(r2_px, 'omitnan');

nTrimL2 = 0;
if CFG.trimL2Sigma > 0
    dev = abs(r2_px - L2_px);
    sig = max(1.4826 * median(dev, 'omitnan'), 0.5);
    badL2 = dev > CFG.trimL2Sigma * sig;
    nTrimL2 = nnz(badL2);
    pxB(badL2,:) = NaN;
    r2_px  = hypot(pxB(:,1)-pxE(:,1), pxB(:,2)-pxE(:,2));
    L2_px  = median(r2_px, 'omitnan');
    L2_sd  = std(r2_px, 'omitnan');
    fprintf('Tip trimmed     : %d detections violated the rigid link\n', nTrimL2);
end

fprintf('L2              : %.2f px  (scatter %.2f px, %.1f%%)\n', ...
        L2_px, L2_sd, 100*L2_sd/L2_px);
fprintf('L2/L1 (exact up to noise) : %.4f\n', L2_px / L1_px);

% Tolerance on the link-2 scatter. With the elbow axis located, a tested
% rig settles at about 3.5-4% (~4 px on a ~120 px link), flat with speed:
% that is the floor for a fast tip on a webcam, not a fault, and a warning
% with nothing to act on just teaches people to ignore warnings. 5% still
% catches every real failure seen in testing -- sticker offset left
% uncorrected (~15-20%), background leaking into the mask (~26%).
if offOK, l2tol = 0.05; else, l2tol = 0.03; end
if L2_sd / L2_px > l2tol
    if ~offOK && CFG.fitElbowOffset
        warning(['Elbow-to-tip distance varies by more than 3%, and the ' ...
                 'elbow axis could not be located (see the message ' ...
                 'above). Part of this scatter is the sticker offset, ' ...
                 'which needs a run where link 2 spins.']);
    elseif ~CFG.fitElbowOffset
        warning(['Elbow-to-tip distance varies by more than 3%. If the ' ...
                 'red marker is not concentric with the elbow bolt, this ' ...
                 'is expected and is NOT tracking error -- set ' ...
                 'CFG.fitElbowOffset = true.']);
    else
        warning(['Elbow-to-tip distance still varies by more than 5% ' ...
                 'after correcting the elbow axis and removing off-ring ' ...
                 'detections. Look at the "tip seen from link 1" plot: a ' ...
                 'thick ring is motion blur (add light); scattered points ' ...
                 'are the mask grabbing background (raise satMinB).']);
    end
end

%% ===================== 6. APPLY THE SCALE ==============================

switch CFG.scaleMode
    case "drop"    % pxPerM already set from the toss
    case "known",  pxPerM = L1_px / CFG.L1_ref_m;
    case "none",   pxPerM = 1;
end

L1_m = L1_px / pxPerM;
L2_m = L2_px / pxPerM;

if CFG.scaleMode ~= "none"
    fprintf('\nScale           : %.1f px/m\n', pxPerM);
    fprintf('L1 recovered    : %.4f m   (caliper %.4f m, %+.1f%%)\n', ...
        L1_m, CFG.L1_ref_m, 100*(L1_m-CFG.L1_ref_m)/CFG.L1_ref_m);
    if isfinite(CFG.L2_ref_m)
        fprintf('L2 recovered    : %.4f m   (caliper %.4f m, %+.1f%%)\n', ...
            L2_m, CFG.L2_ref_m, 100*(L2_m-CFG.L2_ref_m)/CFG.L2_ref_m);
    else
        fprintf('L2 recovered    : %.4f m   (elbow axis to tip sticker)\n', L2_m);
    end
    if CFG.scaleMode == "drop"
        fprintf(['Both are independent of any length measured by hand.\n' ...
                 'They came from gravity.\n']);
    end
end

pxA(dropIdx,:) = NaN;
pxE(dropIdx,:) = NaN;

% Link 1 now runs pivot -> ELBOW AXIS, and link 2 runs elbow axis -> tip
% marker. With the offset fitted these are the real joint positions; with
% it off, pxE is just pxA and nothing changes from before.
x1 = ( pxE(:,1) - pivot_px(1)) / pxPerM;
y1 = (-pxE(:,2) + pivot_px(2)) / pxPerM;
x2 = ( pxB(:,1) - pivot_px(1)) / pxPerM;
y2 = (-pxB(:,2) + pivot_px(2)) / pxPerM;

% Undo camera roll by rotating the whole world frame about the pivot. A
% rotation, not a subtraction from the angles: y has to end up along true
% gravity, because potential energy is computed from it.
if haveZero && rollRad ~= 0
    cr = cos(-rollRad); sr = sin(-rollRad);
    p1 = [cr*x1 - sr*y1, sr*x1 + cr*y1];
    p2 = [cr*x2 - sr*y2, sr*x2 + cr*y2];
    x1 = p1(:,1); y1 = p1(:,2);
    x2 = p2(:,1); y2 = p2(:,2);
end

% Tip detections that JUMP. The ring check above only tests distance from
% the elbow, so a detection can sit on the ring at the wrong ANGLE --
% typically where link 2 passes behind link 1 and the green dot is
% partly hidden. Each one can make the angle unwrapping add a false whole
% turn to theta2: on a tested run released from rest, 4 such frames added
% 6 false turns. gateJumps predicts each tip angle (relative to link 1)
% from steady rotation and drops detections far from the prediction,
% but only if the prediction fails in BOTH time directions, so one bad
% prediction cannot throw out good data. Dropped frames become gaps.
tipJump = false(numel(t), 1);
if CFG.tipJumpGateDeg > 0
    relAng  = atan2(x2 - x1, -(y2 - y1)) - atan2(x1, -y1);
    keepTip = gateJumps(t, wrapPi(relAng), deg2rad(CFG.tipJumpGateDeg), CFG.maxRate);
    tipJump = isfinite(relAng) & ~keepTip;
    x2(tipJump) = NaN; y2(tipJump) = NaN;
    if any(tipJump)
        fprintf(['\nTip detections that jumped: %d frame(s) put the tip more ' ...
                 'than %g deg from where\nsteady rotation predicts, ' ...
                 'looking both forward and backward in time. These are\n' ...
                 'wrong detections, usually where link 2 passes behind ' ...
                 'link 1. They are now gaps.\n'], nnz(tipJump), CFG.tipJumpGateDeg);
    end
end

x1 = fillShortGaps(t, x1, CFG.maxGap_s);
y1 = fillShortGaps(t, y1, CFG.maxGap_s);
x2 = fillShortGaps(t, x2, CFG.maxGap_s);
y2 = fillShortGaps(t, y2, CFG.maxGap_s);

%% ===================== 7. ANGLES AND VELOCITIES ========================

% Predictive unwrap: across a dropout a fast link can turn more than pi,
% and plain unwrap() would then pick the wrong branch -- a 2*pi step in
% the angle and a spike in its rate. See unwrapPred.
th1 = unwrapPred(t, atan2( x1,       -y1       ), CFG.maxRate);
th2 = unwrapPred(t, atan2( x2 - x1, -(y2 - y1) ), CFG.maxRate);

% Too fast for the camera? If link 2 turns close to half a turn between
% frames, which way it went is ambiguous: the angle can slip by a whole
% turn and the velocities around those frames are wrong. On a tested run
% released from rest, link 2 never turned more than ~110 deg per frame at
% 25 fps; spun up by hand, it passed 115 deg seven times.
dth2   = abs(diff(th2));
nFast2 = nnz(dth2(diff(t) < 1.5*median(diff(t))) > 2);
if nFast2 > 0
    fprintf(['\nTOO FAST FOR THE CAMERA: link 2 turned more than 115 deg ' ...
             'between consecutive\nframes %d time(s). The angle may have ' ...
             'slipped by a whole turn there, and the\nvelocities around ' ...
             'those frames are unreliable. Release the pendulum from rest\n' ...
             'instead of spinning it by hand, and add light so the camera ' ...
             'can run at 30 fps.\n'], nFast2);
end

% Roll is already out of the coordinates, so theta1 needs nothing more.
% theta2 still carries the tip sticker's own offset on link 2, which the
% rotation cannot remove because it is fixed in link 2's frame, not the
% camera's. Note this makes theta2 the LINK's angle while (x2,y2) remains
% the MARKER's position -- they differ by that constant.
if haveZero
    th2 = th2 - tipOffRad;
end

[th1s, om1] = smoothDiff(t, th1, CFG);
[th2s, om2] = smoothDiff(t, th2, CFG);

th2rel = th2s - th1s;
om2rel = om2  - om1;

% POSITIONS AND VELOCITIES FROM THE ANGLES, not by smoothing x and y.
%
% Why: when link 2 spins, the tip's x and y oscillate at the spin rate.
% A smoothing window that is long compared with that period averages the
% oscillation away. With halfWin = 4 at 25 fps, the local fit keeps 66%
% of a 20 rad/s oscillation, 37% at 25 rad/s and 5% at 30 rad/s -- so
% smoothing x and y directly flattens exactly the fast spins, and the tip
% velocity and kinetic energy go with them.
%
% The angles do not have that problem. During a spin, theta2 just climbs
% steadily, and a local quadratic follows a steady climb exactly. So
% smooth and differentiate the two angles -- the generalized coordinates
% -- and get positions and velocities from rigid-body kinematics:
%
%     elbow:  x1 = L1 sin th1        y1 = -L1 cos th1
%     tip:    x2 = x1 + L2 sin ph2   y2 =  y1 - L2 cos ph2
%     vx1 = L1 cos th1 * w1          vy1 = L1 sin th1 * w1
%     vx2 = vx1 + L2 cos ph2 * w2    vy2 = vy1 + L2 sin ph2 * w2
%
% where ph2 is the direction to the tip STICKER (the link angle plus the
% sticker's small fixed offset, if the rest recording measured it). This
% is also the honest model: the links ARE rigid, so positions that wander
% off the rigid geometry are measurement noise, not motion.
%
% CFG.kinematicRecon = false restores direct smoothing of x and y, for
% comparison.
x1raw = x1; y1raw = y1; x2raw = x2; y2raw = y2;

if CFG.kinematicRecon
    ph2 = th2s + tipOffRad;          % tipOffRad = 0 when not zeroed
    x1s = L1_m*sin(th1s);            y1s = -L1_m*cos(th1s);
    vx1 = L1_m*cos(th1s).*om1;       vy1 =  L1_m*sin(th1s).*om1;
    x2s = x1s + L2_m*sin(ph2);       y2s = y1s - L2_m*cos(ph2);
    vx2 = vx1 + L2_m*cos(ph2).*om2;  vy2 = vy1 + L2_m*sin(ph2).*om2;
else
    [x1s, vx1]  = smoothDiff(t, x1,  CFG);
    [y1s, vy1]  = smoothDiff(t, y1,  CFG);
    [x2s, vx2]  = smoothDiff(t, x2,  CFG);
    [y2s, vy2]  = smoothDiff(t, y2,  CFG);
end

% Check: how far is the output from what the camera actually saw? On a
% tested run with halfWin = 2 this was ~1.5 px at the elbow and ~7 px at
% the tip, about the tracking noise. Much more than that means the angle
% smoothing is lagging the motion -- shorten halfWin -- or the time base
% is wrong (see the retiming message above).
dTip = hypot(x2s - x2raw, y2s - y2raw) * pxPerM;
dElb = hypot(x1s - x1raw, y1s - y1raw) * pxPerM;
fprintf('\nOutput vs tracked positions: elbow %.2f px RMS, tip %.2f px RMS\n', ...
        sqrt(mean(dElb.^2, 'omitnan')), sqrt(mean(dTip.^2, 'omitnan')));

%% ===================== 8. SAVE ========================================

geom = struct('pivot_px', pivot_px, 'L1_px', L1_px, 'L2_px', L2_px, ...
              'L1_m', L1_m, 'L2_m', L2_m, 'ratio', L2_px/L1_px, ...
              'pxPerM', pxPerM, 'arcDeg', arcDeg, 'circResid_px', circResid, ...
              'nOutliers', numel(rejIdx), 'nDropped', numel(dropIdx), 'nTrimL2', nTrimL2, ...
              'elbowOffset_px', elbowOff, 'elbowOffsetApplied', offOK, ...
              'cameraRoll_deg', rad2deg(rollRad), ...
              'tipMarkerOffset_deg', rad2deg(tipOffRad), 'zeroed', haveZero);

data = table(t, x1s, y1s, vx1, vy1, x2s, y2s, vx2, vy2, ...
                th1s, om1, th2s, om2, th2rel, om2rel, ...
    'VariableNames', {'t_s', ...
        'x1_m','y1_m','vx1_mps','vy1_mps', ...
        'x2_m','y2_m','vx2_mps','vy2_mps', ...
        'theta1_rad','omega1_radps', ...
        'theta2abs_rad','omega2abs_radps', ...
        'theta2rel_rad','omega2rel_radps'});

% Raw tracked pixels too, for anyone who wants to do their own processing.
raw = struct('t_s', t, 'redSticker_px', pxA, 'elbowAxis_px', pxE, ...
             'tipSticker_px', pxB, 'tipClicked', clickedB, ...
             'tipJumpRejected', tipJump, ...
             'pivot_px', pivot_px, ...
             'videoFile', char(videoName), 'videoFrameRate', fpsVideo, ...
             'note', ['image pixels, row index increasing DOWN; ' ...
                      'off-ring tip detections already NaN; ' ...
                      'tipJumpRejected marks tip detections dropped by ' ...
                      'the jump filter (still in tipSticker_px); ' ...
                      'tipClicked marks positions clicked by hand; ' ...
                      'videoFile frame k is row k (empty if not recorded)']);

writetable(data, runName + ".csv");
save(runName + ".mat", 'data', 'CFG', 'cal', 'geom', 'shapeB', 'raw');
fprintf('\nWrote %s.csv and %s.mat\n', runName, runName);
fprintf('  in %s\n', pwd);

%% ===================== 9. PLOTS =======================================

figure('Name','Geometry fit','Position',[80 80 1350 420]);
subplot(1,3,1);
hL = plot(pxA_raw(:,1), pxA_raw(:,2), '.', 'MarkerSize', 4, ...
          'DisplayName', 'red sticker'); hold on;
if ~isempty(rejIdx)
    hL(end+1) = plot(pxA_raw(rejIdx,1), pxA_raw(rejIdx,2), 'mx', 'MarkerSize', 6, ...
                     'DisplayName', 'left out of fit (kept)');
end
if ~isempty(dropIdx)
    hL(end+1) = plot(pxA_raw(dropIdx,1), pxA_raw(dropIdx,2), 'ko', 'MarkerSize', 6, ...
                     'DisplayName', 'dropped (wrong detection)');
end
thc = linspace(0, 2*pi, 200);
hL(end+1) = plot(pivot_px(1) + R1mark_px*cos(thc), pivot_px(2) + R1mark_px*sin(thc), ...
                 'r-', 'LineWidth', 1, 'DisplayName', 'sticker circle');
if offOK
    hL(end+1) = plot(pivot_px(1) + L1_px*cos(thc), pivot_px(2) + L1_px*sin(thc), ...
                     'k--', 'LineWidth', 1, 'DisplayName', 'elbow AXIS circle');
end
hL(end+1) = plot(pivot_px(1), pivot_px(2), 'r+', 'MarkerSize', 14, 'LineWidth', 2, ...
                 'DisplayName', 'fitted pivot');
axis equal ij; grid on;
xlabel('col [px]'); ylabel('row [px]');
title(sprintf('Pivot from the red sticker path (%.0f deg arc)', arcDeg));
legend(hL, 'Location', 'best');

% The tip seen from link 1. In link 1's own frame the elbow axis is a
% fixed point and the tip swings round it, so a correct track is a thin
% circle. Its centre is the elbow axis; the origin is the red sticker.
% A thick ring means motion blur. Points scattered off the ring mean the
% mask grabbed something that was not the tip.
subplot(1,3,2);
if ~isempty(bodyB) && any(ringG)
    % Each element is named as it is drawn, so the legend stays right
    % whichever optional ones (off-ring points, clicks) are present.
    idxRing = find(ringG);
    plot(bodyB(ringG,1), bodyB(ringG,2), '.', 'MarkerSize', 4, ...
         'DisplayName', 'tip'); hold on;
    if ~isempty(ringInl) && any(~ringInl)
        offK = setdiff(idxRing(~ringInl), dropB);
        if ~isempty(offK)
            plot(bodyB(offK,1), bodyB(offK,2), 'mx', 'MarkerSize', 5, ...
                 'DisplayName', 'left out of fit (kept)');
        end
        if ~isempty(dropB)
            plot(bodyB(dropB,1), bodyB(dropB,2), 'rx', 'MarkerSize', 5, ...
                 'DisplayName', 'far off ring (removed)');
        end
    end
    if any(clickedB & ringG)
        ck = clickedB & ringG;
        plot(bodyB(ck,1), bodyB(ck,2), 'gs', 'MarkerSize', 6, ...
             'LineWidth', 1.2, 'DisplayName', 'clicked by hand');
    end
    if isfinite(ringR)
        plot(ringCtr(1) + ringR*cos(thc), ringCtr(2) + ringR*sin(thc), ...
             'k-', 'LineWidth', 1, 'DisplayName', 'fitted ring');
        plot(ringCtr(1), ringCtr(2), 'k+', 'MarkerSize', 14, ...
             'LineWidth', 2, 'DisplayName', 'elbow AXIS');
    end
    plot(0, 0, 'ro', 'MarkerSize', 8, 'LineWidth', 2, ...
         'DisplayName', 'red sticker');
    axis equal; grid on;
    xlabel('along link 1 [px]'); ylabel('across link 1 [px]');
    title(sprintf('Tip seen from link 1 (ring %.1f px RMS)', ringResid));
    legend('Location', 'best');
else
    text(0.5, 0.5, 'elbow-axis fit off', 'HorizontalAlignment','center');
    axis off;
end

subplot(1,3,3);
% Residuals are measured against the JOINT positions actually used, so
% with the elbow offset fitted both traces should now be flat noise.
r1_px = hypot(pxE(:,1)-pivot_px(1), pxE(:,2)-pivot_px(2));
plot(t, r1_px - L1_px, t, r2_px - L2_px, 'LineWidth', 1); grid on;
xlabel('t [s]'); ylabel('length error [px]');
legend('link 1','link 2','Location','best');
title('Rigid-link residuals (should be flat noise)');

figure('Name','Double pendulum tracking','Position',[120 120 1000 700]);
subplot(2,2,1);
plot(x1s, y1s, '-', 'LineWidth', 1); hold on;
plot(x2s, y2s, '-', 'LineWidth', 1);
plot(0, 0, 'k+', 'MarkerSize', 12, 'LineWidth', 2);
axis equal; grid on; xlabel('x [m]'); ylabel('y [m]');
legend('elbow','tip','pivot','Location','best');
title('Trajectory in the swing plane');

subplot(2,2,2);
plot(t, th1s, t, th2s, 'LineWidth', 1); grid on;
xlabel('t [s]'); ylabel('\theta [rad]');
legend('\theta_1','\theta_2 (absolute)','Location','best');
title('Joint angles, unwrapped');

subplot(2,2,3);
plot(t, om1, t, om2, 'LineWidth', 1); grid on;
xlabel('t [s]'); ylabel('\omega [rad/s]');
legend('\omega_1','\omega_2 (absolute)','Location','best');
title('Angular rates');

subplot(2,2,4);
plot(th1s, om1, '-', 'LineWidth', 0.5); grid on;
xlabel('\theta_1 [rad]'); ylabel('\omega_1 [rad/s]');
title('Phase portrait, link 1');

%% ===================== 9b. BLUR BIAS DIAGNOSTIC ========================
% Is the link-2 residual noise, or a speed-dependent bias?
%
% Random noise has no relationship to how fast the marker was moving. Blur
% bias does: the faster the tip, the longer the streak and the further the
% thresholded centroid can sit from the true mid-exposure position. A cloud
% means noise. A trend means blur, and the fix is a shorter shutter -- more
% light -- not more filtering.
%
% The blob's major axis is the direct measurement of the streak: about the
% marker diameter at rest, growing toward (tip speed) x (shutter time)
% under blur, so its slope against speed estimates the effective exposure.

tipSpeed_px = hypot(vx2 - vx1, vy2 - vy1) * pxPerM;   % relative to elbow
resid2      = r2_px - L2_px;
gv = isfinite(tipSpeed_px) & isfinite(resid2);

figure('Name','Tip: blur bias diagnostic','Position',[160 160 1100 400]);

subplot(1,3,1);
plot(tipSpeed_px(gv), resid2(gv), '.', 'MarkerSize', 4); grid on; hold on;
yline(0, 'k:');
xlabel('tip speed relative to elbow [px/s]');
ylabel('link-2 length error [px]');
title('Residual vs speed');

subplot(1,3,2);
if any(isfinite(shapeB(:,2)))
    gm = isfinite(tipSpeed_px) & isfinite(shapeB(:,2));
    plot(tipSpeed_px(gm), shapeB(gm,2), '.', 'MarkerSize', 4); grid on; hold on;
    p = polyfit(tipSpeed_px(gm), shapeB(gm,2), 1);
    xs = linspace(0, max(tipSpeed_px(gm)), 20);
    plot(xs, polyval(p, xs), 'r-', 'LineWidth', 1.5);
    xlabel('tip speed [px/s]'); ylabel('blob major axis [px]');
    title(sprintf('Streak length (slope %.1f ms)', 1000*p(1)));
end

subplot(1,3,3);
if any(isfinite(shapeB(:,1)))
    plot(t, shapeB(:,1), 'LineWidth', 1); grid on; hold on;
    yline(markerCfg(CFG,'B').minBlobPx, 'r--');
    xlabel('t [s]'); ylabel('blob area [px]');
    legend('tip blob area','minBlobPxB','Location','best');
    title('Tip blob area over the run');
end

if nnz(gv) > 50
    sp = tipSpeed_px(gv); rs = abs(resid2(gv));
    qs = quantile(sp, [0.25 0.75]);
    slowRMS = sqrt(mean(rs(sp <= qs(1)).^2));
    fastRMS = sqrt(mean(rs(sp >= qs(2)).^2));
    fprintf('\n--- LINK-2 RESIDUAL vs SPEED ---\n');
    fprintf('Slowest quartile : %.2f px RMS\n', slowRMS);
    fprintf('Fastest quartile : %.2f px RMS\n', fastRMS);
    if fastRMS > 2*slowRMS
        fprintf(['The residual grows strongly with speed. Two causes look ' ...
                 'like this, and\nthe "tip seen from link 1" plot tells ' ...
                 'them apart:\n' ...
                 '  - a THICK ring: motion blur moving the centroid. Add ' ...
                 'light so the\n    camera picks a shorter shutter. ' ...
                 'Filtering will not fix it.\n' ...
                 '  - points SCATTERED off the ring: tip thresholds so loose ' ...
                 'that\n    background leaks into the mask when the real dot ' ...
                 'is faint. Raise\n    satMinB / valMinB (keep them at or ' ...
                 'above about 0.10).\n' ...
                 'Do NOT loosen the thresholds to chase blur: that is how ' ...
                 'the second\nproblem starts.\n']);
    elseif sqrt(mean(resid2(gv).^2)) < 0.05*L2_px
        fprintf(['Small, and it does not depend on speed: this is the ' ...
                 'tracking noise\nfloor. Nothing to fix.\n']);
    else
        fprintf(['It does not grow with speed, but it is large. Look at ' ...
                 'the "tip seen\nfrom link 1" plot: points scattered off ' ...
                 'the ring mean the mask is\ngrabbing something that is not ' ...
                 'the tip.\n']);
    end
end

% Tip blob area percentiles: this is the number to set CFG.minBlobPxB from.
% Set it BELOW the low percentile of the frames you want to keep. Choosing
% it by analogy with the elbow is how you silently delete the fast frames.
abArea = shapeB(isfinite(shapeB(:,1)), 1);
if ~isempty(abArea)
    pc = prctile(abArea, [1 5 25 50 95]);
    fprintf('\n--- TIP BLOB AREA (px) ---\n');
    fprintf('  1%%: %.0f   5%%: %.0f   25%%: %.0f   50%%: %.0f   95%%: %.0f\n', pc);
    fprintf('  Current CFG.minBlobPxB = %d\n', markerCfg(CFG,'B').minBlobPx);
    fprintf(['  Set it below the 5%% value to keep the fast frames. Note ' ...
             'these are\n  the blobs that WERE found -- frames rejected by ' ...
             'the current floor are\n  not in this distribution, so lower ' ...
             'it and re-run to see further down.\n']);
end

%% ===================== 10. INSTRUCTOR MODE =============================
% System identification -- mass properties and viscous bearing friction --
% lives in sysidDP.m, a separate file, so the same fit can be rerun later
% on saved runs (one or several) without the camera. "help sysidDP" has
% the model, the method and the options.

if CFG.instructorMode
    if exist('sysidDP', 'file') ~= 2
        warning(['Instructor mode needs sysidDP.m in the same folder as this ' ...
                 'script (or on the MATLAB path). Skipping.']);
    elseif CFG.scaleMode == "none"
        warning('Instructor mode needs a metric scale. Skipping (scaleMode = "none").');
    else
        sysidDP(runName + ".mat", "m1", CFG.m1_kg, "d1", CFG.d1_m, ...
                "m2", CFG.m2_kg, "d2", CFG.d2_m, "g", CFG.g, ...
                "IdWindow", CFG.idWindow_s, "FricWindow", CFG.fricWindow_s);
    end
end

%% ======================= LOCAL FUNCTIONS ==============================

function assertToolbox(code, name)
    if ~license('test', code)
        error(['%s is required but not licensed on this machine. See the ' ...
               'SETUP block at the top of this file.'], name);
    end
end

function v = askNum(prompt, cur)
    s = input(sprintf('    %s [%g]: ', prompt, cur), 's');
    if isempty(strtrim(s)), v = cur; return; end
    v = str2double(s);
    if isnan(v), fprintf('    not a number, keeping %g\n', cur); v = cur; end
end

function v = askNumNaN(prompt, cur, inherited)
    if isnan(cur), shown = sprintf('inherit=%g', inherited);
    else,          shown = sprintf('%g', cur); end
    s = strtrim(input(sprintf('    %s [%s]: ', prompt, shown), 's'));
    if isempty(s), v = cur; return; end
    if strcmpi(s, 'n'), v = NaN; return; end
    v = str2double(s);
    if isnan(v), fprintf('    not a number, keeping current\n'); v = cur; end
end

function c = markerCfg(CFG, which)
    % Marker B inherits every marker A threshold unless overridden.
    c = CFG;
    if which == 'B'
        if ~isnan(CFG.hueTolB),    c.hueTol    = CFG.hueTolB;    end
        if ~isnan(CFG.satMinB),    c.satMin    = CFG.satMinB;    end
        if ~isnan(CFG.valMinB),    c.valMin    = CFG.valMinB;    end
        if ~isnan(CFG.minBlobPxB), c.minBlobPx = CFG.minBlobPxB; end
    end
end

function countdown(nSec)
    if nSec <= 0, return; end
    fprintf('\n');
    for k = nSec:-1:1
        fprintf('   %d...\n', k);
        beepTone(880, 0.12);
        pause(0.88);
    end
    fprintf('   RECORDING\n');
    beepTone(1760, 0.35);
    pause(0.35);
end

function beepTone(freqHz, durSec)
    fs = 8000;
    tt = 0:1/fs:durSec;
    env = min(1, min(tt, durSec - tt) / 0.01);
    try
        sound(0.25 * sin(2*pi*freqHz*tt) .* env, fs);
    catch
    end
end

% ---------------- miss diagnosis ---------------------------------------

function diagnoseMisses(dbg, hueRef, cfg)
    % For each stored miss, sweep each constraint and report the value that
    % would actually have recovered the marker. Then aggregate, because the
    % number worth acting on is the one most misses agree on.
    [~, ord] = sort([dbg.t]);
    dbg = dbg(ord);

    satNeeded = nan(numel(dbg),1);
    valNeeded = nan(numel(dbg),1);
    hueNeeded = nan(numel(dbg),1);
    blobSeen  = nan(numel(dbg),1);
    nHopeless = 0;

    hFig = figure('Name','Tip miss diagnosis','Position',[100 100 1200 400]);
    stopped = false; i = 0;
    for i = 1:numel(dbg)
        img = dbg(i).frame;

        % Crop around the ELBOW, not the last tip: the elbow is detected
        % essentially always, and the rigid link puts the tip within L2.
        if ~isempty(dbg(i).elbow) && isfinite(dbg(i).radius)
            r  = ceil(dbg(i).radius);
            c0 = round(dbg(i).elbow(1)); r0 = round(dbg(i).elbow(2));
            cc = max(1,c0-r):min(size(img,2), c0+r);
            rr = max(1,r0-r):min(size(img,1), r0+r);
            sub = img(rr, cc, :);
        else
            sub = img;
        end

        hsv = rgb2hsv(im2double(sub));
        H = hsv(:,:,1); S = hsv(:,:,2); V = hsv(:,:,3);
        dh = abs(H - hueRef); dh = min(dh, 1 - dh);

        mHue = dh < cfg.hueTol;
        mHS  = mHue & S > cfg.satMin;
        mHSV = mHS  & V > cfg.valMin;
        blobSeen(i) = largestArea(mHSV);

        figure(hFig); clf;
        subplot(1,4,1); imshow(sub);  title(sprintf('miss %d/%d, t=%.2f s', ...
                                                    i, numel(dbg), dbg(i).t));
        subplot(1,4,2); imshow(mHue); title(sprintf('hue only: %d px', nnz(mHue)));
        subplot(1,4,3); imshow(mHS);  title(sprintf('+ sat: %d px', nnz(mHS)));
        subplot(1,4,4); imshow(mHSV); title(sprintf('+ val: %d px, largest %d', ...
                                                    nnz(mHSV), blobSeen(i)));
        drawnow;

        fprintf('\n  miss %d of %d (t = %.2f s)\n', i, numel(dbg), dbg(i).t);
        fprintf('    pixels passing hue: %5d -> +sat: %5d -> +val: %5d\n', ...
                nnz(mHue), nnz(mHS), nnz(mHSV));
        fprintf('    largest connected blob: %d px (need %d)\n', ...
                blobSeen(i), cfg.minBlobPx);

        satGrid = [cfg.satMin 0.35 0.30 0.25 0.20 0.15 0.12 0.10 0.08 0.05 0.03 0.02];
        for s = satGrid
            if largestArea(mHue & S > s & V > cfg.valMin) >= cfg.minBlobPx
                satNeeded(i) = s; break
            end
        end
        valGrid = [cfg.valMin 0.15 0.12 0.10 0.08 0.05 0.03 0.01];
        for v = valGrid
            if largestArea(mHS & V > v) >= cfg.minBlobPx
                valNeeded(i) = v; break
            end
        end
        hueGrid = [cfg.hueTol 0.08 0.10 0.12 0.15 0.20];
        for h = hueGrid
            if largestArea(dh < h & S > cfg.satMin & V > cfg.valMin) >= cfg.minBlobPx
                hueNeeded(i) = h; break
            end
        end

        msg = {};
        if ~isnan(satNeeded(i)), msg{end+1} = sprintf('satMin <= %.2f', satNeeded(i)); end %#ok<AGROW>
        if ~isnan(valNeeded(i)), msg{end+1} = sprintf('valMin <= %.2f', valNeeded(i)); end %#ok<AGROW>
        if ~isnan(hueNeeded(i)), msg{end+1} = sprintf('hueTol >= %.2f', hueNeeded(i)); end %#ok<AGROW>
        if blobSeen(i) > 0 && blobSeen(i) < cfg.minBlobPx
            msg{end+1} = sprintf('minBlobPx <= %d', max(4, blobSeen(i))); %#ok<AGROW>
        end

        if isempty(msg)
            nHopeless = nHopeless + 1;
            fprintf(['    No threshold recovers it. Either the marker is ' ...
                     'blurred past\n    recognition, or it is physically ' ...
                     'hidden (link 2 folded back\n    over link 1). ' ...
                     'Neither is a software problem.\n']);
        else
            fprintf('    Recovered by: %s\n', strjoin(msg, '  OR  '));
        end

        if i < numel(dbg)
            r = strtrim(input('    [Enter]=next  q=stop: ', 's'));
            if strcmpi(r, 'q'), stopped = true; break; end
        end
    end
    close(hFig);

    seen = tern(stopped, i, numel(dbg));
    fprintf('\n  --- SUMMARY over %d inspected misses ---\n', seen);
    fprintf('  Fixable by satMin : %d\n', nnz(~isnan(satNeeded(1:seen))));
    fprintf('  Fixable by valMin : %d\n', nnz(~isnan(valNeeded(1:seen))));
    fprintf('  Fixable by hueTol : %d\n', nnz(~isnan(hueNeeded(1:seen))));
    fprintf('  Not fixable       : %d (blur or occlusion)\n', nHopeless);

    if any(~isnan(satNeeded(1:seen)))
        % Floored at 0.10: below that, grey background with noisy hue
        % passes the mask, and a frame recovered that way is worse than a
        % gap. Misses that need less are better left as misses.
        sN = satNeeded(1:seen); sN = sN(~isnan(sN));
        sugg = max(0.10, 0.8*median(sN));
        fprintf('\n  Suggested: CFG.satMinB = %.2f', sugg);
        if any(sN < 0.10)
            fprintf(['   (%d miss(es) would need less than 0.10 --\n' ...
                     '  leave those as gaps; going lower lets background ' ...
                     'into the mask)'], nnz(sN < 0.10));
        end
        fprintf('\n');
    end
    if any(~isnan(valNeeded(1:seen)))
        vN = valNeeded(1:seen); vN = vN(~isnan(vN));
        fprintf('  Suggested: CFG.valMinB = %.2f\n', max(0.10, 0.8*median(vN)));
    end
    b = blobSeen(1:seen); b = b(b > 0);
    if ~isempty(b)
        % Floored at 10: a few-pixel fragment of a dot that is normally
        % hundreds of pixels is a sliver of a smeared streak, and its
        % centroid is not where the marker was.
        fprintf('  Suggested: CFG.minBlobPxB = %d\n', max(10, floor(0.8*median(b))));
    end
    fprintf(['\n  A few percent of misses is fine: they become short gaps, ' ...
             'and the angle\n  smoothing carries across them. Do NOT ' ...
             'loosen thresholds to recover\n  every last frame -- a ' ...
             'recovered frame with background in the mask is a\n  wrong ' ...
             'position, which is worse than a gap.\n']);
end

function a = largestArea(mask)
    st = regionprops(mask, 'Area');
    if isempty(st), a = 0; else, a = max([st.Area]); end
end

function [sub, off] = cropAround(img, ctr, r)
    % Square crop of half-width r around ctr, clipped to the image edges.
    % Full-frame pixel = crop pixel + off. No centre: the whole frame.
    sub = img; off = [0 0];
    if isempty(ctr) || ~isfinite(r), return; end
    r  = ceil(r);
    c0 = round(ctr(1)); r0 = round(ctr(2));
    cc = max(1, c0 - r) : min(size(img,2), c0 + r);
    rr = max(1, r0 - r) : min(size(img,1), r0 + r);
    if isempty(cc) || isempty(rr), return; end
    sub = img(rr, cc, :);
    off = [cc(1) - 1, rr(1) - 1];
end

function [pxB, clicked] = clickMisses(dbg, pxB, hueRef, cfg)
    % Fill missed tip frames by hand. Each stored miss is shown zoomed in
    % around the elbow, with the tip's position on the nearest frames
    % before and after marked as a guide. Next to the picture are the same
    % three masks the miss diagnosis shows -- hue only, + saturation,
    % + value (what the detector actually used) -- because a smeared dot
    % that is hard to see in the picture is often obvious in the hue
    % mask. All four panels share pixel coordinates, so a click in any of
    % them lands in the same place.
    %   left click            the tip is here
    %   Enter or right click  not visible: leave it as a gap
    %   b                     back one frame, to redo it
    %   q                     stop; the rest stay as gaps
    n = size(pxB, 1);
    clicked = false(n, 1);
    [~, ord] = sort([dbg.k]);
    dbg = dbg(ord);
    nD = numel(dbg);
    decided = false(nD, 1);

    fprintf(['\n  LEFT-CLICK the centre of the green dot, or the middle of ' ...
             'its smear.\n  ENTER or RIGHT-CLICK if it is not visible ' ...
             '(it stays a gap).\n  b = back one frame,  q = stop.\n']);

    hFig = figure('Name', 'Click the missed tip', 'NumberTitle', 'off', ...
                  'Position', [40 40 980 760]);
    i = 1;
    while i <= nD
        k   = dbg(i).k;
        off = dbg(i).off;
        img = dbg(i).frame;

        % Nearest frames on either side that have a tip -- tracked, or
        % clicked earlier in this pass.
        has = isfinite(pxB(:,1)); has(k) = false;
        kp = find(has(1:k-1), 1, 'last');
        kn = k + find(has(k+1:end), 1, 'first');

        % Same masks as the miss diagnosis.
        hsv  = rgb2hsv(im2double(img));
        dh   = abs(hsv(:,:,1) - hueRef); dh = min(dh, 1 - dh);
        mHue = dh < cfg.hueTol;
        mHS  = mHue & hsv(:,:,2) > cfg.satMin;
        mHSV = mHS  & hsv(:,:,3) > cfg.valMin;
        panels = {img, mHue, mHS, mHSV};
        names  = {sprintf('picture  (missed tip %d of %d, frame %d)', i, nD, k), ...
                  sprintf('hue only: %d px', nnz(mHue)), ...
                  sprintf('+ saturation: %d px', nnz(mHS)), ...
                  sprintf('+ value (what the detector used): %d px', nnz(mHSV))};

        figure(hFig); clf;
        for pnl = 1:4
            subplot(2, 2, pnl);
            imshow(panels{pnl}); hold on;
            if ~isempty(kp)
                p = pxB(kp,:) - off;
                plot(p(1), p(2), 'c+', 'MarkerSize', 16, 'LineWidth', 1.5);
            end
            if ~isempty(kn)
                p = pxB(kn,:) - off;
                plot(p(1), p(2), 'mx', 'MarkerSize', 16, 'LineWidth', 1.5);
            end
            if ~isempty(dbg(i).elbow)
                plot(dbg(i).elbow(1), dbg(i).elbow(2), 'ro', ...
                     'MarkerSize', 10, 'LineWidth', 1.5);
            end
            if clicked(k)
                p = pxB(k,:) - off;
                plot(p(1), p(2), 'gs', 'MarkerSize', 12, 'LineWidth', 2);
            end
            title(names{pnl}, 'FontSize', 10);
        end

        if isempty(kp), sBefore = 'none'; else, sBefore = sprintf('%d frame(s) earlier', k - kp); end
        if isempty(kn), sAfter  = 'none'; else, sAfter  = sprintf('%d frame(s) later', kn - k); end
        sgtitle({['LEFT-CLICK the green dot in ANY panel  |  ENTER or ' ...
                  'RIGHT-CLICK: not visible  |  b: back  |  q: stop'], ...
                 sprintf(['cyan +: tip %s     magenta x: tip %s     ' ...
                          'red o: red sticker     green square: your click'], ...
                         sBefore, sAfter)}, 'FontSize', 11);
        drawnow;

        try
            [x, y, b] = ginput(1);
        catch
            break                                % figure closed: stop
        end

        if isempty(b) || b == 3                  % Enter or right click: skip
            if clicked(k)                        % came back to undo a click
                pxB(k,:) = NaN; clicked(k) = false;
            end
            decided(i) = true;
            i = i + 1;
        elseif b == 1                            % left click: tip is here
            if x < 0.5 || y < 0.5 || x > size(img,2) + 0.5 || y > size(img,1) + 0.5
                fprintf('    (that click was outside the image -- try again)\n');
            else
                pxB(k,:) = [x y] + off; clicked(k) = true;
                decided(i) = true;
                i = i + 1;
            end
        elseif b == 98                           % b: back one
            i = max(1, i - 1);
        elseif b == 113 || b == 27               % q or Esc: stop
            break
        end                                      % any other key: ignored
    end
    if isgraphics(hFig), close(hFig); end

    nC = nnz(clicked); nR = nnz(decided);
    fprintf('  Clicked %d, skipped %d', nC, nR - nC);
    if nR < nD
        fprintf(', %d not looked at (left as gaps)', nD - nR);
    end
    fprintf('.\n  Tip now present in %.1f%% of frames.\n', ...
            100*mean(isfinite(pxB(:,1))));
end

% ---------------- geometry ---------------------------------------------

function [ctr, R, arcDeg, resid, inl] = fitCircle(x, y, refine, trimSigma)
    % Circle fit with iterative outlier rejection. Plain least squares has
    % no defense against detections that landed on something other than the
    % marker. The scale estimate uses the MAD rather than the standard
    % deviation, because the standard deviation is itself wrecked by the
    % outliers it is supposed to find.
    x = x(:); y = y(:);
    if numel(x) < 5
        error('Need at least 5 points to fit a circle; got %d.', numel(x));
    end

    inl = true(size(x));
    for pass = 1:5
        [ctr, R] = circleCore(x(inl), y(inl), refine);
        if trimSigma <= 0, break; end
        dev = abs(hypot(x - ctr(1), y - ctr(2)) - R);
        sig = max(1.4826 * median(dev(inl)), 0.5);
        newInl = dev < trimSigma * sig;
        if nnz(newInl) < max(5, 0.5*numel(x)), break; end
        if isequal(newInl, inl), break; end
        inl = newInl;
    end

    dev   = abs(hypot(x - ctr(1), y - ctr(2)) - R);
    resid = sqrt(mean(dev(inl).^2));
    ang    = unwrap(atan2(y(inl) - ctr(2), x(inl) - ctr(1)));
    arcDeg = rad2deg(max(ang) - min(ang));
end

function [ctr, R] = circleCore(x, y, refine)
    % Kasa algebraic fit, optionally polished by Gauss-Newton on the true
    % geometric cost sum( (r_i - R)^2 ).
    sx = mean(x); sy = mean(y);
    u = x - sx; v = y - sy;

    A = [2*u, 2*v, ones(numel(u),1)];
    b = u.^2 + v.^2;
    p = A \ b;
    a0 = p(1); b0 = p(2);
    R  = sqrt(p(3) + a0^2 + b0^2);

    if refine
        for it = 1:20
            dx = u - a0; dy = v - b0;
            d  = hypot(dx, dy); d(d < eps) = eps;
            f  = d - R;
            J  = [-dx./d, -dy./d, -ones(size(d))];
            step = J \ (-f);
            a0 = a0 + step(1); b0 = b0 + step(2); R = R + step(3);
            if norm(step) < 1e-9, break; end
        end
    end
    ctr = [a0 + sx, b0 + sy];
end

function [ctr, W, tiltDeg, axDeg, ab] = fitEllipseRectify(x, y)
    % Fits an ellipse to a track that should be a circle and returns the
    % 2x2 map W that undoes the foreshortening. Weak-perspective model:
    % removes foreshortening, not true perspective or lens distortion.
    x = x(:); y = y(:);
    g = isfinite(x) & isfinite(y);  x = x(g); y = y(g);

    mx = mean(x); my = mean(y);
    s  = sqrt(2) / mean(hypot(x-mx, y-my));
    u  = (x-mx)*s;  v = (y-my)*s;

    D = [u.^2, u.*v, v.^2, u, v, ones(numel(u),1)];
    [~,~,V] = svd(D, 0);
    p = V(:,end);
    A=p(1); B=p(2); C=p(3); Dc=p(4); E=p(5); F=p(6);

    if (4*A*C - B^2) <= 0
        error('Conic fit is not an ellipse. Almost always too short an arc.');
    end

    M0 = [A, B/2; B/2, C];
    c0 = -M0 \ [Dc/2; E/2];
    F0 = F + 0.5*(Dc*c0(1) + E*c0(2));

    [Vv, Lam] = eig(M0);
    semi = sqrt(-F0 ./ diag(Lam));
    [semi, k] = sort(semi, 'descend');
    eMaj = Vv(:,k(1));  eMin = Vv(:,k(2));

    a = semi(1)/s;  b = semi(2)/s;
    ctr = [mx; my] + c0/s;  ctr = ctr(:)';
    ab  = [a b];

    tiltDeg = acosd(min(b/a, 1));
    axDeg   = atan2d(eMin(2), eMin(1));

    Rm = [eMaj'; eMin'];
    W  = Rm' * diag([1, a/b]) * Rm;
end

function pxPerM = scaleFromDrop(t, px, CFG)
    % Fit y_px(t) = c0 + c1 t + c2 t^2 over the airborne samples. Image
    % rows increase downward, so 2*c2 is +g in px/s^2.
    g = isfinite(px(:,1));
    if nnz(g) < 8
        error(['Only %d frames of the toss were tracked. Need at least 8 ' ...
               'for a usable parabola.'], nnz(g));
    end
    tt = t(g); yy = px(g,2); xx = px(g,1);

    T0 = max(std(tt), eps);
    c  = polyfit((tt - mean(tt))/T0, yy, 2);
    a_px = 2*c(1) / T0^2;

    yhat = polyval(c, (tt - mean(tt))/T0);
    rms  = sqrt(mean((yy - yhat).^2));

    cx   = polyfit((tt - mean(tt))/T0, xx, 2);
    axpx = 2*cx(1) / T0^2;

    if a_px <= 0
        error('Fitted vertical acceleration is not downward.');
    end

    pxPerM = a_px / CFG.g;
    fprintf('\nDrop fit: %d samples, vertical accel %.0f px/s^2, RMS %.2f px\n', ...
            nnz(g), a_px, rms);
    fprintf('          horizontal accel %.0f px/s^2 (want near zero)\n', axpx);
    fprintf('          scale = %.1f px/m\n', pxPerM);
    if abs(axpx) > 0.15*a_px
        warning(['Horizontal acceleration is %.0f%% of vertical. The camera ' ...
                 'is probably tilted relative to gravity.'], 100*abs(axpx)/a_px);
    end
end

% ---------------- capture ----------------------------------------------

function [vw, fname] = openRunVideo(runName, fps, profile)
    % Opens a video file for the run: <runName>_video.mp4 (or .avi). Frame k
    % of the video is row k of the data (start-up black frames are not
    % written). The frame rate written into the file is the one measured
    % in the rest recording; the exact time of every frame is raw.t_s in
    % the .mat file. Tries the requested profile, then Motion JPEG AVI.
    vw = [];  fname = "";
    profiles = unique([string(profile), "Motion JPEG AVI"], 'stable');
    for pr = profiles
        try
            v = VideoWriter(char(runName + "_video"), char(pr));
            v.FrameRate = fps;
            if isprop(v, 'Quality'), v.Quality = 90; end
            open(v);
            vw = v;  fname = string(v.Filename);
            return
        catch err
            fprintf('  (could not open a "%s" video: %s)\n', pr, err.message);
        end
    end
    fprintf('  The video will NOT be saved; the tracking is unaffected.\n');
end

function varargout = captureTrack(src, CFG, cal, nMarkers, vw)
    % Pulls frames one at a time and processes each immediately, so memory
    % stays flat regardless of run length. vw (optional): an open
    % VideoWriter; every frame that becomes a data row is written to it.
    if nargin < 5, vw = []; end
    backlog = 0;                % most frames waiting in the camera buffer
    nMax = ceil(CFG.duration * CFG.targetFPS * 1.5) + 60;
    t   = nan(nMax,1);
    pxA = nan(nMax,2);
    pxB = nan(nMax,2);
    shB = nan(nMax,3);          % [area, majorAxis, minorAxis] for the tip
    lastA = []; lastB = []; k = 0;

    cfgA = markerCfg(CFG, 'A');
    cfgB = markerCfg(CFG, 'B');

    r2buf = [];                 % running elbow-to-tip distances, pixels
    L2est = NaN;

    % Missed tip frames, stored as crops around the elbow. 'k' is the row
    % in the output arrays; 'off' converts crop pixels back to full-frame
    % pixels (full = crop + off); 'elbow' is in CROP pixels.
    dbg = struct('frame', {}, 't', {}, 'elbow', {}, 'radius', {}, ...
                 'k', {}, 'off', {});
    nDbg = 0; nMissB = 0; nBlack = 0;

    startSource(src, CFG);
    while true
        [img, tk, ok] = nextFrame(src, CFG);
        if ~ok, break; end

        % AVFoundation buffers a few empty frames right after the trigger.
        % They are not data: logging them would corrupt the timebase and
        % show up as a burst of misses at t = 0.
        if mean(img(:)) < 5
            nBlack = nBlack + 1;
            continue
        end

        k = k + 1; if k > nMax, k = nMax; break; end
        t(k) = tk;
        if ~isempty(vw), writeVideo(vw, img); end
        if src.mode == "iat"
            backlog = max(backlog, src.obj.FramesAvailable);
        end

        cB = []; sB = []; tipRad = NaN;
        if CFG.detector == "color"
            cA = findColorBlob(img, cal.hueA, cfgA, lastA, CFG.gateRadius);

            if strcmp(nMarkers,'double')
                % Anchor the tip search on the CURRENT elbow. The rigid
                % link puts the tip within L2 of it, so this window is
                % always in the right place -- unlike a window around the
                % last tip, which goes stale the moment the tip is lost.
                if CFG.tipGateFromElbow && ~isempty(cA) && isfinite(L2est)
                    tipCtr = cA;  tipRad = CFG.tipGateSlack * L2est;
                elseif CFG.tipGateFromElbow && ~isempty(cA)
                    tipCtr = cA;  tipRad = Inf;    % L2 not known yet
                else
                    tipCtr = lastB; tipRad = CFG.gateRadius;
                end
                [cB, sB] = findColorBlob(img, cal.hueB, cfgB, tipCtr, tipRad);
            end
        else
            [cA, cB] = findTags(img, CFG);
        end

        if ~isempty(cA), pxA(k,:) = cA; lastA = cA; end
        if ~isempty(cB)
            pxB(k,:) = cB; lastB = cB;
            if ~isempty(sB), shB(k,:) = sB; end
            if ~isempty(cA)
                r2buf(end+1) = hypot(cB(1)-cA(1), cB(2)-cA(2)); %#ok<AGROW>
                if numel(r2buf) >= 10, L2est = median(r2buf); end
            end
        elseif strcmp(nMarkers,'double') && CFG.keepMisses > 0
            % Keep every miss up to keepMisses. Past that, reservoir
            % sampling: a uniform sample from the WHOLE run, not just
            % whatever happens first.
            nMissB = nMissB + 1;
            if nDbg < CFG.keepMisses
                nDbg = nDbg + 1; slot = nDbg;
            else
                j = randi(nMissB);
                if j <= CFG.keepMisses, slot = j; else, slot = 0; end
            end
            if slot > 0
                cropR = tern(isfinite(tipRad), tipRad, 150);
                [sub, off] = cropAround(img, cA, cropR + 10);
                dbg(slot).frame  = sub;
                dbg(slot).t      = tk;
                if isempty(cA), dbg(slot).elbow = [];
                else,           dbg(slot).elbow = cA - off; end
                dbg(slot).radius = cropR;
                dbg(slot).k      = k;
                dbg(slot).off    = off;
            end
        end

        if mod(k, 30) == 0
            fprintf('  %5.1f s   A %s   B %s\n', t(k)-t(1), ...
                tern(isempty(cA),'MISS','ok  '), tern(isempty(cB),'MISS','ok  '));
        end
    end

    if nBlack > 0
        fprintf('  (discarded %d black frames at acquisition start)\n', nBlack);
    end
    if backlog > 2*CFG.targetFPS
        fprintf(['  (processing fell up to %d frames behind the camera. Nothing ' ...
                 'was lost, but the\n   waiting frames sit in memory; on a long ' ...
                 'run, set CFG.saveVideo = false if\n   MATLAB runs short of ' ...
                 'memory.)\n'], backlog);
    end
    if isfinite(L2est)
        fprintf('  (tip search radius settled at %.0f px, L2est %.0f px)\n', ...
                CFG.tipGateSlack*L2est, L2est);
    end
    if k == 0
        error('No frames were captured. Run imaqreset and try again.');
    end

    t = t(1:k) - t(1);
    if strcmp(nMarkers,'double')
        varargout = {t, pxA(1:k,:), pxB(1:k,:), dbg, shB(1:k,:)};
    else
        varargout = {t, pxA(1:k,:)};
    end
end

function s = openSource(CFG)
    s = struct('mode', CFG.source);

    if CFG.source == "videofile"
        if ~isfile(CFG.videoFile)
            error('Video file not found: %s', CFG.videoFile);
        end
        s.obj = VideoReader(CFG.videoFile);
        s.mode = "videofile";
        return
    end

    if CFG.camMode == "iat"
        assertToolbox('image_acquisition_toolbox','Image Acquisition Toolbox');

        % A crashed or interrupted run leaves a videoinput object alive and
        % holding the camera, and the next run fails with "Device may be in
        % use". Clearing the workspace variable does NOT release it: the
        % object lives in the toolbox's own registry. imaqreset is the only
        % thing that clears it.
        if CFG.resetOnStart
            imaqreset;
            pause(0.5);
        end

        hw = imaqhwinfo;
        if isempty(hw.InstalledAdaptors)
            error(['No Image Acquisition adaptors found. Install the ' ...
                   '"Image Acquisition Toolbox Support Package for OS ' ...
                   'Generic Video Interface" from Add-Ons, then restart ' ...
                   'MATLAB. See the SETUP block at the top of this file.']);
        end
        ad = hw.InstalledAdaptors{1};

        % Select by NAME, not index. Device indices shift whenever a
        % Continuity Camera iPhone appears or disappears.
        info  = imaqhwinfo(ad);
        names = string({info.DeviceInfo.DeviceName});
        k = find(contains(names, CFG.camName, 'IgnoreCase', true));
        if isempty(k)
            error(['No device matching "%s". Devices found: %s\n' ...
                   'If the camera is plugged in, try imaqreset. If an ' ...
                   'iPhone is listed, disable Continuity Camera on it.'], ...
                   CFG.camName, strjoin(names, ', '));
        elseif numel(k) > 1
            error('Ambiguous camera name "%s": matched %s', ...
                  CFG.camName, strjoin(names(k), ', '));
        end
        id = info.DeviceInfo(k).DeviceID;

        % Format names are platform-specific: a macOS string such as
        % "YCbCr422_960x540" does not exist on Windows, where the same
        % camera offers "MJPG_1280x720", "YUY2_640x480" and so on. Asking
        % for one that does not exist is an error, not a warning, so fall
        % back to the device default rather than refusing to run.
        s.obj = [];
        if strlength(CFG.camFormat) > 0
            try
                s.obj = videoinput(ad, id, char(CFG.camFormat));
            catch
                fprintf(['\nFormat "%s" is not offered by this camera on ' ...
                         'this platform.\nFalling back to its default. ' ...
                         'Formats it does offer:\n'], CFG.camFormat);
                try
                    f = info.DeviceInfo(k).SupportedFormats;
                    for q = 1:min(numel(f), 12)
                        fprintf('    %s\n', f{q});
                    end
                    fprintf(['Set CFG.camFormat to one of these, or leave ' ...
                             'it "" to keep the default.\n\n']);
                catch
                end
            end
        end
        if isempty(s.obj)
            s.obj = videoinput(ad, id);
        end
        s.obj.ReturnedColorSpace = 'rgb';
        s.obj.Timeout = 5;
        triggerconfig(s.obj, 'manual');

        % macOS delivers real frames only while the stream is RUNNING, and
        % preview() is what starts it. The preview stays up for the whole
        % session; closeSource shuts it down. Harmless on Windows.
        hp = preview(s.obj);
        s.prevFig = ancestor(hp, 'figure');
        set(s.prevFig, 'Name', 'Camera preview - DO NOT CLOSE');

        img = [];
        tWarm = tic;
        while toc(tWarm) < 6
            img = getsnapshot(s.obj);
            if mean(img(:)) > 5, break; end
            pause(0.1);
        end
        if isempty(img) || mean(img(:)) <= 5
            closeSource(s);
            error(['Camera opened but is still returning black frames. ' ...
                   'This is almost always a permission problem -- see the ' ...
                   'CAMERA PERMISSION section at the top of this file.']);
        end
        pause(1.0);     % let auto exposure and white balance converge
        s.mode = "iat";
    else
        s.obj = webcam(CFG.camDevice);
        try, s.obj.Resolution = char(CFG.resolution); catch, end
        s.mode = "webcam";
    end
end

function img = grabOne(s)
    switch s.mode
        case "iat"
            img = [];
            tw = tic;
            while toc(tw) < 3
                img = getsnapshot(s.obj);
                if mean(img(:)) > 5, return; end
                pause(0.1);
            end
            if isfield(s,'prevFig') && ~isgraphics(s.prevFig)
                error(['Camera returned black frames and the preview ' ...
                       'window is gone. Closing it stops the stream. Run ' ...
                       'imaqreset, rerun, and leave the preview open.']);
            end
            error('Camera returned only black frames for 3 s.');

        case "webcam",    img = snapshot(s.obj);
        case "videofile", img = read(s.obj, 1);
    end
end

function startSource(s, CFG)
    if s.mode == "iat"
        % Extra frames cover the black ones that get discarded, so the run
        % still lasts the requested duration.
        s.obj.FramesPerTrigger = ceil(CFG.duration * CFG.targetFPS) + 30;
        start(s.obj); trigger(s.obj);
    end
end

function [img, tk, ok] = nextFrame(s, CFG)
    persistent t0
    img = []; tk = NaN; ok = false;
    switch s.mode
        case "iat"
            while s.obj.FramesAvailable == 0
                if ~isrunning(s.obj), return; end
                pause(0.002);
            end
            [img, ts] = getdata(s.obj, 1);
            tk = ts(1); ok = true;              % hardware timestamp

        case "webcam"
            if isempty(t0), t0 = tic; end
            tk = toc(t0);
            if tk > CFG.duration, t0 = []; return; end
            img = snapshot(s.obj); ok = true;

        case "videofile"
            if ~hasFrame(s.obj), return; end
            img = readFrame(s.obj); tk = s.obj.CurrentTime; ok = true;
    end
end

function closeSource(s)
    switch s.mode
        case "iat"
            if isfield(s,'prevFig') && isgraphics(s.prevFig)
                try, stoppreview(s.obj); catch, end
                close(s.prevFig);
            end
            try, stop(s.obj); catch, end
            delete(s.obj);
        case "webcam"
            clear s.obj;
    end
end

% ---------------- detection --------------------------------------------

function [hueA, hueB] = sampleMarkerHues(frame)
    % Click both markers and take the median hue of a small patch around
    % each click. A patch median is far more stable than a single pixel,
    % which can land on a specular highlight.
    f = figure('Name','Marker calibration'); imshow(frame); hold on;
    title('Click the CENTER of the RED (elbow) dot.');
    pA = ginput(1); [hueA, satA, valA] = sampleHue(frame, pA);
    plot(pA(1), pA(2), 'wo', 'MarkerSize', 12, 'LineWidth', 2);

    title('Click the CENTER of the GREEN (tip) dot.');
    pB = ginput(1); [hueB, satB, valB] = sampleHue(frame, pB);
    plot(pB(1), pB(2), 'ws', 'MarkerSize', 12, 'LineWidth', 2);

    fprintf('Sampled: elbow hue %.3f (sat %.2f, val %.2f)\n', hueA, satA, valA);
    fprintf('         tip   hue %.3f (sat %.2f, val %.2f)\n', hueB, satB, valB);

    % Hue is the angle around the colour wheel, so it becomes meaningless
    % as a pixel approaches grey -- the angle of a zero-length vector. A
    % washed-out or badly lit marker gives an unstable reference that will
    % drift during the run.
    checkSample('elbow', satA, valA);
    checkSample('tip',   satB, valB);

    pause(0.8); close(f);
end

function checkSample(name, s, v)
    if s < 0.20
        fprintf(['  WARNING: the %s marker is nearly grey (saturation ' ...
                 '%.2f). Hue is\n           unreliable there, so ' ...
                 'detection will be erratic. More light,\n           a ' ...
                 'more saturated marker, or a click closer to the middle ' ...
                 'of\n           the dot will all help.\n'], name, s);
    end
    if v < 0.15
        fprintf(['  WARNING: the %s marker is very dark (value %.2f). ' ...
                 'Add light.\n'], name, v);
    end
    if v > 0.97
        fprintf(['  WARNING: the %s marker is blown out (value %.2f). A ' ...
                 'clipped\n           highlight has no colour left in ' ...
                 'it. Move the lamp off-axis\n           or bounce it.\n'], name, v);
    end
end

function [h, s, v] = sampleHue(img, p)
    % Median H, S and V over a small patch. S and V are returned so the
    % caller can judge whether the hue is trustworthy at all.
    hsv = rgb2hsv(im2double(img));
    c = round(p(1)); r = round(p(2));
    rr = max(1,r-3):min(size(img,1), r+3);
    cc = max(1,c-3):min(size(img,2), c+3);
    hp = hsv(rr, cc, 1);  sp = hsv(rr, cc, 2);  vp = hsv(rr, cc, 3);
    h = median(hp(:));  s = median(sp(:));  v = median(vp(:));
end

function mask = colorMask(img, hueRef, cfg)
    hsv = rgb2hsv(im2double(img));
    H = hsv(:,:,1); S = hsv(:,:,2); V = hsv(:,:,3);
    dh = abs(H - hueRef);
    dh = min(dh, 1 - dh);        % hue is circular: 0.99 sits next to 0.01
    mask = dh < cfg.hueTol & S > cfg.satMin & V > cfg.valMin;
    mask = bwareaopen(mask, cfg.minBlobPx);
end

function [nBlob, aMax] = maskStats(mask)
    st = regionprops(mask, 'Area');
    nBlob = numel(st);
    if nBlob == 0, aMax = 0; else, aMax = max([st.Area]); end
end

function [c, shape] = findColorBlob(img, hueRef, cfg, center, radius)
    % Searches a square window of the given radius around the given center.
    % The caller decides that center: for the elbow it is the last elbow,
    % for the tip it is the CURRENT elbow (see captureTrack).
    %
    % Also returns the blob's [area, majorAxis, minorAxis]. Under motion
    % blur the blob stretches into a streak, so the major axis is a direct
    % measurement of how far the marker moved during the exposure.
    offset = [0 0]; sub = img; gated = false;
    if ~isempty(center) && isfinite(radius)
        r = ceil(radius);
        c0 = round(center(1)); r0 = round(center(2));
        cc = max(1, c0-r):min(size(img,2), c0+r);
        rr = max(1, r0-r):min(size(img,1), r0+r);
        sub = img(rr, cc, :);
        offset = [cc(1)-1, rr(1)-1];
        gated = true;
    end
    [c, shape] = blobCentroid(colorMask(sub, hueRef, cfg));
    if ~isempty(c), c = c + offset; return; end

    % Gate came up empty. A full-frame search recovers from a genuine
    % dropout, but it is also how a stray same-coloured object gets adopted
    % as the marker, so it is optional.
    if gated && cfg.gateFallback
        [c, shape] = blobCentroid(colorMask(img, hueRef, cfg));
    end
end

function [c, shape] = blobCentroid(mask)
    % Largest connected component wins. regionprops averages member pixel
    % coordinates, so the centroid is subpixel.
    c = []; shape = [];
    st = regionprops(mask, 'Area', 'Centroid', 'MajorAxisLength', 'MinorAxisLength');
    if isempty(st), return; end
    [~, i] = max([st.Area]);
    c = st(i).Centroid;                  % [col row]
    shape = [st(i).Area, st(i).MajorAxisLength, st(i).MinorAxisLength];
end

function [cA, cB] = findTags(img, CFG)
    cA = []; cB = [];
    [ids, loc] = readAprilTag(img, char(CFG.tagFamily));
    for i = 1:numel(ids)
        ctr = mean(loc(:,:,i), 1);       % centroid of the four corners
        if ids(i) == CFG.tagIdElbow, cA = ctr; end
        if ids(i) == CFG.tagIdTip,   cB = ctr; end
    end
end

% ---------------- signal processing ------------------------------------

function y = fillShortGaps(t, x, maxGap)
    % Bridge dropouts shorter than maxGap. Longer gaps stay NaN so they
    % cannot masquerade as data.
    y = x; good = isfinite(x);
    if nnz(good) < 2, return; end
    y = interp1(t(good), x(good), t, 'linear', NaN);
    tg = t(good); bad = find(diff(tg) > maxGap);
    for i = 1:numel(bad)
        y(t > tg(bad(i)) & t < tg(bad(i)+1)) = NaN;
    end
end

function y = unwrapPred(t, x, maxRate)
    % Unwrap an angle using its recent RATE to predict each next sample.
    %
    % Plain unwrap() assumes consecutive valid samples differ by less than
    % pi. Across a dropout a fast link breaks that: at 30 rad/s a
    % three-frame gap at 25 fps is about 3.6 rad, so unwrap() picks the
    % wrong branch and leaves a 2*pi step -- which then shows up as a huge
    % spike in the angular rate. Choosing the branch nearest
    %     predicted = last angle + last rate * elapsed time
    % moves the pi tolerance onto the PREDICTION instead, which the rate
    % gets right to a small fraction of a radian over a few frames. On
    % gap-free data it gives the same answer as unwrap().
    %
    % Two guards, because a rate estimate feeds every later prediction and
    % one bad one compounds: the rate is not updated across an interval
    % shorter than half the typical one (a mis-stamped frame turned 0.3
    % rad of real motion in 0.7 ms into "450 rad/s" and the angle ran away
    % by hundreds of radians), and it is capped at maxRate.
    if nargin < 3, maxRate = 80; end
    y = x;
    g = find(isfinite(x(:)) & isfinite(t(:)));
    if numel(g) < 2, return; end
    dtTyp = median(diff(t(g)));
    rate = 0;
    for k = 2:numel(g)
        i = g(k); j = g(k-1);
        dt   = t(i) - t(j);
        pred = y(j) + rate*dt;
        y(i) = x(i) + 2*pi*round((pred - x(i)) / (2*pi));
        if dt > 0.5*dtTyp
            rate = max(-maxRate, min(maxRate, (y(i) - y(j)) / dt));
        end
    end
end

function [tf, per, nGlitch, nDrop, maxErr, nStall, nAside] = retimeFrames(t, pxA, pxB)
    % Rebuild frame times from the camera's own frame clock.
    %
    % The camera exposes frames on a steady clock. The driver stamps each
    % frame when it is DELIVERED, which wobbles by up to ~27 ms, and when
    % the computer is busy it can stall: nothing for a while, then the
    % backlog in a burst, sometimes with a frame lost. So:
    %   1. Split the run at every long interval (more than 1.5 periods).
    %      Fit one period with a separate offset for each piece, setting
    %      aside stamps far off their piece's clock (the late burst).
    %   2. The jump in offset across each long interval says how many
    %      frames it really lost.
    %   3. The stamps cannot say WHICH frames of a stall are missing. If
    %      the sticker tracks pxA, pxB are given, try every placement
    %      within the stall and keep the one where the stickers move most
    %      smoothly -- if it is clearly smoother than the stamps' guess.
    %   4. Fit  time = offset + period * slot  through the trustworthy
    %      stamps, and return the fitted times.
    %
    % maxErr is how far the trustworthy stamps sit from that clock, and
    % nAside how many stamps were set aside as delivered late. A few tens
    % of ms and a handful set aside is normal. More than a frame and a
    % half, or many set aside, means the frame rate genuinely changed and
    % the caller should not use the fit.
    t = t(:); n = numel(t); tf = t;
    per = NaN; nGlitch = 0; nDrop = 0; maxErr = NaN; nStall = 0; nAside = 0;
    if n < 10, return; end
    dt  = diff(t);
    med = median(dt);
    if ~(med > 0), return; end
    good   = [true; dt > 0.5*med];       % a frame stamped right on top of the last is mis-stamped
    brk    = find(dt > 1.5*med);         % long interval between frames brk and brk+1
    nStall = numel(brk);

    % 1. One period, and one offset for each piece between long intervals.
    st  = [1; brk + 1];  en = [brk; n];  nS = numel(st);  segLen = en - st + 1;
    seg = repelem((1:nS)', segLen);
    seg = seg(:);                        % (a scalar repelem gives a row)
    j   = (1:n)' - st(seg);              % frame number within its piece, from 0
    A   = [j, full(sparse((1:n)', seg, 1, n, nS))];
    use = good;
    for it = 1:3
        for q = 1:nS                     % every piece keeps at least one stamp
            m = seg == q;
            if ~any(use(m))
                if any(good(m)), use(m) = good(m); else, use(m) = true; end
            end
        end
        x   = A(use,:) \ t(use);
        r   = t - A*x;
        use = good & abs(r) <= robustTol(r(good), med);
    end
    P = x(1);  a = x(2:end);
    if ~(P > 0.5*med && P < 1.5*med), return; end

    % 2. Frames lost in each long interval.
    add = zeros(n-1, 1);
    for q = 1:nS-1
        add(brk(q)) = max(0, round((a(q+1) - a(q))/P - segLen(q)));
    end

    % 3. Where in each stall were they lost?
    if nargin >= 3 && sum(add) > 0
        try
            add = placeByMotion(add, brk, dt, P, pxA, pxB);
        catch err
            fprintf('  (retiming: motion check skipped: %s)\n', err.message);
        end
    end

    % 4. One steady clock through the trustworthy stamps.
    s   = [0; cumsum(1 + add)];
    B   = [s, ones(n, 1)];
    use = good;
    for it = 1:3
        c   = B(use,:) \ t(use);
        r   = t - B*c;
        use = good & abs(r) <= robustTol(r(good), med);
    end
    if nnz(use) < 2, return; end
    per     = c(1);
    tf      = c(2) + per*s;
    maxErr  = max(abs(t(use) - tf(use)));
    tf      = tf - tf(1);
    nGlitch = nnz(dt < 0.5*med);
    nDrop   = sum(add);
    nAside  = nnz(good & ~use);
end

function tol = robustTol(r, med)
    % How far a stamp may sit from the clock before it is set aside: three
    % robust standard deviations of the residuals, and at least a quarter
    % of a frame.
    sig = 1.4826 * median(abs(r - median(r)));
    tol = max(3*sig, 0.25*med);
end

function add = placeByMotion(add, brk, dt, P, pxA, pxB)
    % Long intervals within 12 frames of each other are one stall. A frame
    % lost in a stall was exposed during it, so it belongs in one of the
    % slots the stall's long intervals span. Try every placement of the
    % stall's lost frames there (at most 3), and keep the one where both
    % stickers move most smoothly: a missing frame shows up as one step
    % twice as long as its neighbours. The stamps' guess is replaced only
    % if the best placement is at least 20% smoother; near a turning
    % point the motion gives no clear answer.
    n   = numel(add) + 1;
    brk = brk(:);
    grp = [0; cumsum(diff(brk) > 12)];
    for g = 0:grp(end)
        b = brk(grp == g);
        M = sum(add(b));
        if M < 1 || M > 3, continue; end
        i0 = b(1);
        i1 = min(n-1, max(b + ceil(dt(b)/P)));
        L  = i1 - i0 + 1;
        f0 = max(1, i0-2);  f1 = min(n, i1+3);
        c0 = stallCost(add, i0, i1, add(i0:i1), f0, f1, pxA, pxB);
        combos = nchoosek(1:L+M-1, M) - (0:M-1);   % M lost frames among L intervals, repeats allowed
        best = [];  cb = Inf;
        for r = 1:size(combos, 1)
            loc = accumarray(combos(r,:)', 1, [L 1]);
            c   = stallCost(add, i0, i1, loc, f0, f1, pxA, pxB);
            if c < cb, cb = c; best = loc; end
        end
        if cb < 0.8*c0, add(i0:i1) = best; end
    end
end

function c = stallCost(add, i0, i1, loc, f0, f1, pxA, pxB)
    % How unevenly the two stickers move over frames f0..f1 if the lost
    % frames sit at loc (intervals i0..i1): the summed squared second
    % differences of position against slot number. Frames with a missed
    % sticker are skipped.
    add(i0:i1) = loc;
    s = [0; cumsum(1 + add)];
    c = 0;
    for trk = {pxA, pxB}
        p = trk{1};
        for k = f0+1:f1-1
            q = p(k-1:k+1, :);
            if ~all(isfinite(q(:))), continue; end
            d2 = ((q(3,:) - q(2,:))/(s(k+1) - s(k)) - (q(2,:) - q(1,:))/(s(k) - s(k-1))) ...
                 * 2/(s(k+1) - s(k-1));
            c = c + sum(d2.^2);
        end
    end
end

function keep = gateJumps(t, x, gate, maxRate)
    % Keep only angle samples consistent with steady rotation. A
    % constant-rate predictor runs forward and then backward in time; a
    % sample is dropped only if BOTH directions reject it. x may be
    % wrapped: each pass resolves the 2*pi branch against its prediction.
    t = t(:); x = x(:);
    fwd  = gatePass(t, x, gate, maxRate);
    bwd  = flipud(gatePass(-flipud(t), flipud(x), gate, maxRate));
    keep = isfinite(x) & (fwd | bwd);
end

function acc = gatePass(t, x, gate, maxRate)
    % One direction of gateJumps. Predict each sample from the last
    % accepted one and the current rate; reject if the (wrapped) miss
    % exceeds the gate. After 3 rejections in a row the predictor is
    % assumed lost and restarts from the next sample, so it cannot lock
    % out good data for long.
    n = numel(x); acc = false(n, 1);
    g = find(isfinite(x) & isfinite(t));
    if numel(g) < 3, acc(g) = true; return; end
    resetAfter = 3;
    j = g(1); yj = x(j); acc(j) = true;
    rate = 0; haveRate = false; nRej = 0;
    for m = 2:numel(g)
        i  = g(m);
        dt = t(i) - t(j);
        if ~haveRate || nRej >= resetAfter
            e    = wrapPi(x(i) - yj);              % nearest branch
            val  = yj + e;
            rate = max(-maxRate, min(maxRate, e / dt));
            haveRate = true;
        else
            pred = yj + rate*dt;
            e    = wrapPi(x(i) - pred);
            if abs(e) > gate
                nRej = nRej + 1;
                continue
            end
            val  = pred + e;
            rate = max(-maxRate, min(maxRate, (val - yj) / dt));
        end
        acc(i) = true; yj = val; j = i; nRej = 0;
    end
end

function a = wrapPi(a)
    % Wrap angles to [-pi, pi). (wrapToPi needs the Mapping Toolbox.)
    a = mod(a + pi, 2*pi) - pi;
end

function y = unwrapNaN(x)
    % unwrap() cannot cross NaNs. Unwrap the valid samples and put them
    % back; a jump hidden inside a gap is genuinely unrecoverable.
    y = x; g = isfinite(x);
    if nnz(g) < 2, return; end
    y(g) = unwrap(x(g));
end

function [xs, dxs] = smoothDiff(t, x, CFG)
    % Dispatcher for the two smoothing/differentiation methods.
    switch CFG.diffMethod
        case "spline",  [xs, dxs] = splineDiff(t, x, CFG.splineP);
        otherwise,      [xs, dxs] = localPolyDiff(t, x, CFG.halfWin, CFG.polyOrder);
    end
end

function [xs, dxs] = localPolyDiff(t, x, halfWin, polyOrder)
    % Savitzky-Golay style local fit: at each sample fit a polynomial over
    % a sliding window using the ACTUAL timestamps, then evaluate it and
    % its derivative at the window centre.
    %
    % This is a FILTER with an explicit bias/variance knob, not an
    % approximation scheme. Fitting in time rather than sample index
    % matters: frame intervals jitter, and fixed-coefficient S-G filters
    % silently assume uniform sampling. Being local, a bad patch of data
    % only corrupts its own neighbourhood.
    t = t(:); x = x(:); n = numel(t);
    xs = nan(n,1); dxs = nan(n,1);

    ws = warning('off','MATLAB:polyfit:RepeatedPointsOrRescale');
    cleanup = onCleanup(@() warning(ws)); %#ok<NASGU>

    % Short gaps. If missing samples leave too few points in the window,
    % borrow just enough of the NEAREST points from one frame further out.
    % That fills the first and last frame (which otherwise have only 3
    % points at halfWin = 2) and bridges gaps of up to maxBridge frames.
    % On a tested run a bridged 2-frame gap was off by ~7 px at the tip,
    % about the tracking noise; a 3-frame gap by ~14 px, so those stay
    % NaN -- they cannot masquerade as data. Clicking (section 4c) is the
    % way to fill longer ones.
    maxWiden  = 1;
    maxBridge = 2;
    nNeed = polyOrder + 2;
    ok = isfinite(x) & isfinite(t);
    gapLen = zeros(n, 1);                    % length of the gap each row is in
    d  = diff([0; ~ok; 0]);
    g0 = find(d == 1); g1 = find(d == -1) - 1;
    for g = 1:numel(g0), gapLen(g0(g):g1(g)) = g1(g) - g0(g) + 1; end

    for i = 1:n
        idx = max(1, i-halfWin) : min(n, i+halfWin);
        idx = idx(ok(idx));
        if numel(idx) < nNeed && gapLen(i) <= maxBridge
            cand = max(1, i-halfWin-maxWiden) : min(n, i+halfWin+maxWiden);
            cand = cand(ok(cand));
            if numel(cand) >= nNeed
                [~, o] = sort(abs(t(cand) - t(i)));
                idx = sort(cand(o(1:nNeed)));
            end
        end
        if numel(idx) < nNeed, continue; end
        tau = t(idx) - t(i);
        T0  = max(std(tau), eps);            % normalize for conditioning
        p   = polyfit(tau / T0, x(idx), polyOrder);
        xs(i)  = p(end);                     % value at tau = 0
        dxs(i) = p(end-1) / T0;              % rescale d/dtau back to d/dt
    end
end

function [xs, dxs] = splineDiff(t, x, p)
    % Penalised smoothing spline. Minimises a weighted sum of squared
    % residuals plus the integrated squared second derivative, so the
    % smoothing parameter trades fit against roughness directly rather than
    % through a window length. Derivatives are analytic (fnder), and
    % non-uniform sampling and gaps need no special handling.
    %
    % Being GLOBAL is the trade against localPolyDiff: a bad patch of data
    % influences the whole record, mildly. Needs Curve Fitting Toolbox.
    t = t(:); x = x(:); n = numel(t);
    xs = nan(n,1); dxs = nan(n,1);
    g = isfinite(t) & isfinite(x);
    if nnz(g) < 6, return; end

    pp  = csaps(t(g), x(g), p);
    dpp = fnder(pp);
    xs(g)  = fnval(pp,  t(g));
    dxs(g) = fnval(dpp, t(g));
end

function s = stdOmit(px)
% Worst-axis scatter of a marker track, used to judge whether the
% pendulum was genuinely still during the rest recording.
s = 0;
if isempty(px), return; end
g = isfinite(px(:,1));
if nnz(g) < 5, return; end
s = max(std(px(g,1)), std(px(g,2)));
end

function out = tern(cond, a, b)
    if cond, out = a; else, out = b; end
end
