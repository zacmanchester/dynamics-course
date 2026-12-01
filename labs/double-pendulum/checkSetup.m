function checkSetup()
%CHECKSETUP  Pre-lab setup check for the 16.07 double-pendulum tracking lab.
%
%   RUN THIS BEFORE THE LAB. Put this file in a folder, open it in MATLAB,
%   press Run (or type  checkSetup  in the Command Window), and read the
%   summary at the bottom.
%
%   It checks, in order:
%     1. MATLAB version
%     2. The toolboxes the lab needs
%     3. The camera hardware support package
%     4. What cameras MATLAB can see
%     5. Whether MATLAB has CAMERA PERMISSION from the operating system
%        YOU DO NOT NEED THE LAB WEBCAM FOR THIS. The check uses whatever
%        camera your machine already has, normally the built-in one. The
%        operating system grants camera access to MATLAB as an
%        application, not to one particular camera, so passing this with
%        the built-in camera means you will pass it with the lab webcam.
%        It is worth checking now because denied permission returns black
%        frames rather than an error, and fixing it needs a full MATLAB
%        restart.
%     6. Whether it can write data files where you are working
%     7. Whether the lab script itself is where MATLAB can find it
%
%   Nothing here is destructive. It opens a camera briefly, writes and
%   deletes one small temporary file, and changes no settings.
%
%   IF SOMETHING FAILS: the summary tells you what to do. Fix it before
%   the lab — the downloads are large and the lab wifi will not enjoy
%   twenty groups installing at once.
%
%   IF YOU GET STUCK: copy EVERYTHING this prints and bring it with you,
%   or send it ahead. The output says exactly where it stopped.

clc;
results = struct('name', {}, 'status', {}, 'advice', {});

fprintf('\n');
fprintf('========================================================\n');
fprintf('  16.07 double pendulum lab -- setup check\n');
fprintf('  %s\n', char(datetime('now')));
fprintf('========================================================\n');

isWin = ispc;  isMac = ismac;
if isWin,      osName = 'Windows';
elseif isMac,  osName = 'macOS';
else,          osName = 'Linux';
end
fprintf('Platform       : %s\n', osName);
fprintf('Working folder : %s\n\n', pwd);

%% ---- 1. MATLAB version ------------------------------------------------
section('1. MATLAB version');

rel = version('-release');              % e.g. '2026a'
yr  = str2double(rel(1:4));
let = lower(rel(end));
fprintf('   MATLAB R%s\n', rel);

if yr > 2020 || (yr == 2020 && let >= 'b')
    record('MATLAB version', 'PASS', '');
else
    record('MATLAB version', 'FAIL', ...
        sprintf(['R%s is older than R2020b. Install a current MATLAB ' ...
                 'from MIT IS&T.'], rel));
end

%% ---- 2. Toolboxes -----------------------------------------------------
section('2. Toolboxes');

% license() says you are ALLOWED to use it. exist() says it is actually
% INSTALLED. Both have to be true, and a selective install is the usual
% reason they disagree.
checkToolbox('Image Processing Toolbox',   'image_toolbox',             'regionprops', true);
checkToolbox('Image Acquisition Toolbox',  'image_acquisition_toolbox', 'imaqhwinfo',  true);
checkToolbox('Computer Vision Toolbox',    'video_and_image_blockset',  'readAprilTag', false);
checkToolbox('Curve Fitting Toolbox',      'curve_fitting_toolbox',     'csaps',       false);

fprintf(['   (The last two are optional: Computer Vision is only for ' ...
         'AprilTag mode,\n    Curve Fitting only for the spline ' ...
         'differentiation option.)\n']);

%% ---- 3. Hardware support package --------------------------------------
section('3. Camera support package');

% Image Acquisition Toolbox ships with NO camera drivers. Without the
% support package it installs cleanly and then finds nothing at all,
% which is the single most common way this setup fails.
adaptors = {};
if exist('imaqhwinfo', 'file')
    try
        ws = warning('off', 'all');
        imaqreset;
        hw = imaqhwinfo;
        warning(ws);
        adaptors = hw.InstalledAdaptors;
    catch ME
        warning(ws);
        fprintf('   imaqhwinfo failed: %s\n', ME.message);
    end
end

if isempty(adaptors)
    record('OS Generic Video Interface support package', 'FAIL', ...
        ['Install it: Home tab -> Add-Ons -> Get Hardware Support ' ...
         'Packages, search "OS Generic Video Interface", install, then ' ...
         'RESTART MATLAB.']);
else
    fprintf('   Adaptors installed: %s\n', strjoin(adaptors, ', '));
    record('OS Generic Video Interface support package', 'PASS', '');
end

if exist('webcam', 'file')
    record('USB Webcams support package', 'PASS', '');
else
    record('USB Webcams support package', 'WARN', ...
        ['Not installed. It is a free fallback if the main camera path ' ...
         'misbehaves. Add-Ons -> "MATLAB Support Package for USB Webcams".']);
end

%% ---- 4. What cameras can MATLAB see? ----------------------------------
section('4. Cameras found');

devNames = strings(0); devIDs = []; adaptorUsed = '';

if ~isempty(adaptors)
    adaptorUsed = adaptors{1};
    try
        info = imaqhwinfo(adaptorUsed);
        for i = 1:numel(info.DeviceInfo)
            devNames(end+1) = string(info.DeviceInfo(i).DeviceName); %#ok<AGROW>
            devIDs(end+1)   = info.DeviceInfo(i).DeviceID;           %#ok<AGROW>
            fprintf('   [%d] %s\n', devIDs(end), devNames(end));
        end
    catch ME
        fprintf('   Could not list devices: %s\n', ME.message);
    end
end

if isempty(devNames)
    record('At least one camera visible', 'FAIL', ...
        ['No cameras found. If the support package just installed, ' ...
         'restart MATLAB. Otherwise check that a camera is connected ' ...
         'and not in use by another application.']);
else
    record('At least one camera visible', 'PASS', '');
    if any(contains(devNames, "iPhone", 'IgnoreCase', true))
        record('Continuity Camera present', 'WARN', ...
            ['An iPhone is showing up as a camera. It appears and ' ...
             'disappears, which shifts the device numbering. Turn it ' ...
             'off on the phone: Settings -> General -> AirPlay & ' ...
             'Continuity -> Continuity Camera.']);
    end
end

%% ---- 5. Can MATLAB actually get a picture? ----------------------------
section('5. Camera PERMISSION test');

% WHICH CAMERA: whatever this machine already has, which for most of you
% is the built-in one above the screen. You do not need the lab webcam for
% this check, and you are not expected to have it yet.
%
% WHY THAT IS ENOUGH: the operating system grants camera access PER
% APPLICATION, not per camera. macOS asks "may MATLAB use the camera";
% Windows has one "let desktop apps access your camera" switch. So if
% MATLAB can pull a real picture from your built-in camera tonight, it
% will have permission for the lab webcam on Friday too. That is the part
% worth catching early, because fixing it needs a full MATLAB restart on
% macOS and sometimes an administrator on a managed Windows machine.
%
% WHY THE TEST IS "IS IT BLACK" AND NOT "DID IT OPEN": denied permission
% does not raise an error on macOS. It hands back frames that are entirely
% black, which looks like a hardware fault and is not one.
%
% WHAT THIS CANNOT TELL YOU: whether that particular lab webcam
% enumerates, what its format strings are, or whether your USB port can
% carry it. Those need the camera in your hand, so they happen in the lab.
camOK = false; usedName = '';

if ~isempty(devNames)
    % If a USB webcam happens to already be plugged in, prefer it; it is a
    % slightly better rehearsal. Otherwise the built-in camera is fine.
    pick = find(contains(devNames, "C270", 'IgnoreCase', true), 1);
    if isempty(pick)
        pick = find(~contains(devNames, "iPhone", 'IgnoreCase', true), 1);
    end
    if isempty(pick), pick = 1; end

    usedName = char(devNames(pick));
    fprintf('   Testing with: %s\n', usedName);
    if ~contains(usedName, 'C270', 'IgnoreCase', true)
        fprintf(['   (Your built-in camera. That is expected -- this is a ' ...
                 'permission\n    test, and permission is granted to ' ...
                 'MATLAB, not to one camera.)\n']);
    end

    vid = [];
    try
        ws = warning('off', 'all');
        vid = videoinput(adaptorUsed, devIDs(pick));
        vid.ReturnedColorSpace = 'rgb';
        vid.Timeout = 5;
        triggerconfig(vid, 'manual');

        res = vid.VideoResolution;
        fprintf('   Default format: %s (%d x %d)\n', vid.VideoFormat, res(1), res(2));

        % macOS only delivers frames while the stream is RUNNING, and
        % preview() is what starts it.
        hp = preview(vid);
        pf = ancestor(hp, 'figure');
        set(pf, 'Name', 'Setup check - closes by itself');

        img = []; tw = tic;
        while toc(tw) < 8
            img = getsnapshot(vid);
            if mean(img(:)) > 5, break; end
            pause(0.2);
        end

        lvl = mean(img(:));
        stoppreview(vid);
        if isgraphics(pf), close(pf); end
        warning(ws);

        fprintf('   Mean brightness of the test frame: %.1f (0 = black)\n', lvl);
        if lvl > 5
            camOK = true;
            record('MATLAB has camera permission', 'PASS', '');
        else
            record('MATLAB has camera permission', 'FAIL', permissionAdvice(isMac));
        end

    catch ME
        warning(ws);
        fprintf('   Error: %s\n', ME.message);
        if contains(ME.message, 'in use', 'IgnoreCase', true)
            record('MATLAB has camera permission', 'FAIL', ...
                ['The camera is in use by another application. Close ' ...
                 'Zoom, Teams, FaceTime, Photo Booth and any browser tab ' ...
                 'using the camera, then run this check again.']);
        else
            record('MATLAB has camera permission', 'FAIL', ...
                ['Could not open the camera. Full message above. ' ...
                 permissionAdvice(isMac)]);
        end
    end

    if ~isempty(vid) && isvalid(vid), delete(vid); end
    imaqreset;
else
    record('MATLAB has camera permission', 'WARN', ...
        ['Could not test it: this machine has no camera MATLAB can see. ' ...
         'If your laptop has no built-in camera that is fine, but you ' ...
         'will be testing permission for the first time in the lab, so ' ...
         'arrive early. If it DOES have one, something is wrong -- see ' ...
         'the support package check above.']);
end

%% ---- 6. Can it write data files here? ---------------------------------
section('6. Write access');

testFile = fullfile(pwd, 'setupcheck_tmp.csv');
try
    writetable(table((1:3)', (4:6)', 'VariableNames', {'a','b'}), testFile);
    delete(testFile);
    record('Can write files in this folder', 'PASS', '');
catch ME
    record('Can write files in this folder', 'FAIL', ...
        sprintf(['Cannot write to %s (%s). Move to a normal folder in ' ...
                 'your home directory -- not inside an application ' ...
                 'folder or a read-only share.'], pwd, ME.message));
end

%% ---- 7. Is the lab script findable? -----------------------------------
section('7. Lab script');

if exist('trackDoublePendulum', 'file')
    record('trackDoublePendulum.m on the path', 'PASS', '');
else
    record('trackDoublePendulum.m on the path', 'WARN', ...
        ['Not found. Download it and put it in this folder (or any ' ...
         'folder on the MATLAB path) before the lab.']);
end

%% ---- Summary ----------------------------------------------------------
fprintf('\n========================================================\n');
fprintf('  SUMMARY\n');
fprintf('========================================================\n');

nFail = 0; nWarn = 0;
for i = 1:numel(results)
    fprintf('  %-6s  %s\n', results(i).status, results(i).name);
    if strcmp(results(i).status, 'FAIL'), nFail = nFail + 1; end
    if strcmp(results(i).status, 'WARN'), nWarn = nWarn + 1; end
end

todo = results(ismember({results.status}, {'FAIL','WARN'}));
if ~isempty(todo)
    fprintf('\n--------------------------------------------------------\n');
    fprintf('  WHAT TO DO\n');
    fprintf('--------------------------------------------------------\n');
    for i = 1:numel(todo)
        fprintf('\n  [%s] %s\n', todo(i).status, todo(i).name);
        fprintf('        %s\n', wrapText(todo(i).advice, 66, '        '));
    end
end

fprintf('\n========================================================\n');
if nFail == 0 && nWarn == 0
    fprintf('  ALL CHECKS PASSED. You are ready for the lab.\n');
elseif nFail == 0
    fprintf('  No failures, %d warning(s). You can run the lab, but read\n', nWarn);
    fprintf('  the warnings above.\n');
else
    fprintf('  %d CHECK(S) FAILED. Fix these BEFORE the lab.\n', nFail);
    fprintf('  Re-run checkSetup afterwards to confirm.\n');
end
fprintf('========================================================\n');

if camOK
    fprintf(['\nNote: the camera test above used %s.\n' ...
             'You will plug in the lab webcam on Friday. You do not need ' ...
             'it now --\ncamera permission belongs to MATLAB, not to one ' ...
             'camera, so passing\nthat test with any camera means you ' ...
             'will pass it with the lab one.\n'], usedName);
end
fprintf('\nIf anything failed, copy this whole output and bring it with you.\n\n');

%% ---- helpers ----------------------------------------------------------
    function section(title)
        fprintf('\n--- %s %s\n', title, repmat('-', 1, max(0, 50 - numel(title))));
    end

    function record(name, status, advice)
        results(end+1) = struct('name', name, 'status', status, 'advice', advice); %#ok<AGROW>
        fprintf('   %-6s %s\n', status, name);
    end

    function checkToolbox(name, licCode, probeFcn, required)
        hasLic = license('test', licCode);
        hasFcn = exist(probeFcn, 'file') > 0;
        if hasLic && hasFcn
            record(name, 'PASS', '');
        elseif required
            record(name, 'FAIL', sprintf( ...
                ['Not available (licensed: %d, installed: %d). Re-run the ' ...
                 'MATLAB installer and tick %s, or add it from Add-Ons. ' ...
                 'Use your MIT license -- it covers every toolbox.'], ...
                hasLic, hasFcn, name));
        else
            record(name, 'WARN', sprintf( ...
                'Not available. Optional for this lab (%s).', probeFcn));
        end
    end
end

function s = permissionAdvice(isMac)
if isMac
    s = ['The camera opened but every frame was black. On macOS that ' ...
         'almost always means permission is denied: System Settings -> ' ...
         'Privacy & Security -> Camera, enable MATLAB, then QUIT MATLAB ' ...
         'COMPLETELY (Cmd-Q) and reopen it. The permission is only read ' ...
         'when MATLAB starts.'];
else
    s = ['The camera opened but every frame was black. Settings -> ' ...
         'Privacy & security -> Camera: turn on BOTH "Camera access" and ' ...
         '"Let desktop apps access your camera" (the second one is the ' ...
         'one that governs MATLAB). Also close Zoom, Teams and any ' ...
         'browser tab using the camera.'];
end
end

function out = wrapText(txt, width, indent)
% Wrap advice text so it stays readable in the Command Window.
words = strsplit(txt, ' ');
lines = {}; cur = '';
for i = 1:numel(words)
    if isempty(cur)
        cur = words{i};
    elseif numel(cur) + 1 + numel(words{i}) <= width
        cur = [cur ' ' words{i}]; %#ok<AGROW>
    else
        lines{end+1} = cur; %#ok<AGROW>
        cur = words{i};
    end
end
if ~isempty(cur), lines{end+1} = cur; end
out = strjoin(lines, [newline indent]);
end
