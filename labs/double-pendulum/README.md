# Double pendulum: tracking and system identification

MATLAB tools for the 16.07 double-pendulum lab. A webcam tracks a red
sticker near the elbow and a green sticker at the tip. The script recovers
the pivot, both link lengths and the true elbow axis from the motion itself,
and writes joint angles, rates and positions. Separate tools fit the
pendulum's mass properties and bearing friction from saved runs, and play
runs back over their video.

| File | What it is | Needs |
|---|---|---|
| `trackDoublePendulum.m` | The lab script: capture, tracking, geometry, angles and rates, saved results | Camera, Image Processing and Image Acquisition Toolboxes, OS Generic Video Interface support package |
| `checkSetup.m` | Checks a laptop is ready before the lab | — |
| `sysidDP.m` | Fits mass properties and viscous bearing friction from one or more saved runs | MATLAB only |
| `animateDP.m` | Plays a run back: recorded video with the tracking overlaid, beside an animation of the fitted model | MATLAB only |
| `runTests.m` | Checks `sysidDP` and `animateDP` end to end on `data/`, checks the retiming on a run that stalled, and code-checks every file | MATLAB only |
| `data/` | Example runs from 1 and 2 Dec 2026 | — |
| `tests/` | Timestamps and sticker tracks from a run that stalled, used by `runTests` | — |

## Trying it out

Everything except step 5 runs without the pendulum or a camera. Clone the
repository, open MATLAB in the folder, then:

1. **Run the checks.** `runTests` should end with `ALL CHECKS PASSED`.
   The code check needs R2022b or newer and is skipped on older versions.

2. **Play back a run.**
   ```matlab
   animateDP("data/dp_run_20261202_1818")
   ```
   Left: the recorded video with the tracked stickers (circles) and the
   fitted links (white) drawn on top; they should sit on the stickers.
   Right: the same motion in metres.

3. **Fit the pendulum.**
   ```matlab
   R = sysidDP("data/dp_run_20261202_1818")
   ```
   Expect equivalent pendulum lengths of about 0.143 m (link 1) and 0.106 m
   (link 2), β ≈ 0.099, and fitted friction accounting for about 93% of the
   energy lost. The two halves of the run should agree on the pivot/elbow
   friction split. Passing several runs fits them together; passing link
   masses gives kg and kg·m² (see *System identification*).

4. **Run the full tracker on a saved video.** In the settings block of
   `trackDoublePendulum.m` set
   ```matlab
   CFG.source    = "videofile";
   CFG.videoFile = "data/dp_run_20261202_1818_video.mp4";
   ```
   and run it. Click the red dot, then the green one; continue through
   the mask check; answer `n` to clicking missed frames. It tracks the
   video, recovers the geometry and writes a new `dp_run_*` file in this
   folder. Expect about 0.122 m for link 2 and `Dropped as wrong: 0`. In
   this mode there is no rest recording, so camera roll is not corrected,
   and times come from the video file. Set `CFG.source` back to
   `"camera"` afterwards.

5. **Record a live run.** With a Logitech C270 plugged in, run
   `checkSetup`, then `trackDoublePendulum` and follow *Recording a run*
   below. A run lasts about 72 s and also saves a video of about 160 MB.

## Recording a run

1. Run `checkSetup` once to confirm the toolboxes, support package and
   camera permission.
2. Open `trackDoublePendulum.m`. The header lists installation steps and
   known pitfalls; every setting is in the `CFG` block below it. Run it and
   follow the prompts: aim the camera, click the two stickers, check the
   colour masks, record 3 s hanging at rest, then release the pendulum from
   a large angle. **Don't touch the camera between the rest recording and
   the run, and release from rest rather than spinning it by hand**: at
   25 fps a hand-spun link 2 turns too far between frames to track.
3. Each run writes `dp_run_YYYYMMDD_HHMM.csv`, `.mat` and `_video.mp4`
   to the working folder. Frame *k* of the video is row *k* of the data.

## System identification

```matlab
R = sysidDP("data/dp_run_20261201_1729");                 % one run
R = sysidDP(["runA", "runB"], "m1", 0.20, "d1", 0.10, ...  % runs fitted together,
            "m2", 0.05, "d2", 0.06);                       % with weighed links
```

**Model.** Two rigid links. θ₁ and θ₂ are absolute angles from the
downward vertical, ω = θ̇, and ω_r = ω₂ − ω₁. Friction is viscous at each
bearing: torque C_v1·ω₁ at the pivot and C_v2·ω_r at the elbow.

```
T = a/2 ω1² + L1 b cos(θ2−θ1) ω1 ω2 + c/2 ω2²
V = g k (1 − cos θ1) + g b (1 − cos θ2)

a = I1 + m2 L1²   (I1: link 1 about the pivot)
b = m2 d2         (d2: elbow axis to link 2's centre of mass)
c = I2 + m2 d2²   (I2: link 2 about its own centre of mass)
k = m1 d1 + m2 L1 (d1: pivot axis to link 1's centre of mass)
```

The motion fixes these only up to one common factor, so they are fitted
relative to k. Weighing the links supplies the scale.

**Method.** There are two stages, and every equation is integrated over a
window so no accelerations are needed.
1. **Inertias:** the energy balance and both Lagrange equations, over
   1-second windows, solved by non-negative least squares.
2. **Friction:** with the inertias fixed, the energy balance alone, over
   5-second windows. This needs only the energy at each window's two ends.
   At 25 fps that is far more accurate than integrating the fast swings,
   which was the step that ruined friction estimates at this frame rate.

`help sysidDP` has the details. In simulation with this rig's tracking
noise and missed frames, a 60-second run recovered both viscous
coefficients within about 15%, and the pivot/elbow split within a few
percentage points.

**What to measure.** Weights are optional:

| Measured | Result |
|---|---|
| Nothing | Equivalent pendulum lengths and friction, relative to k. β (= b/k) runs about 13% low, because rate smoothing at 25 fps lags in fast swings. |
| Link 2's mass and balance point | Physical units, but they inherit that β error |
| Both links' masses and balance points | Physical units, with β exact |

Weigh each link with everything that turns with it. For friction, record
long runs that wind down: `CFG.duration` is 60 s by default. The 1 Dec example runs
are 18 s, so they determine the inertias well but friction only weakly
(friction-fit R² about 0.2). The 2 Dec run is 72 s and winds down almost
to rest: friction-fit R² 0.48, and the fitted friction accounts for 93% of
the energy lost.

`trackDoublePendulum` calls `sysidDP` at the end of each run when
`CFG.instructorMode = true`.

## Playback

```matlab
animateDP("data/dp_run_20261202_1818")
animateDP(run, "Speed", 0.25, "Start", 2, "Stop", 8)
animateDP(run, "Export", "playback.mp4")
```

`dp_run_20261202_1818` has its video, so it plays with the tracking drawn
over the footage. The 1 Dec runs were recorded before video saving was
added, so they play the model only.

## Example data

All taken in an office with a Logitech C270 at 1280 × 720 and 25 fps,
released from rest. Each run has a `.mat` and a `.csv`.

| Run | Length | Notes |
|---|---|---|
| `dp_run_20261201_1700` to `_1729` (five runs) | 18 s | White background |
| `dp_run_20261202_1818` | 72 s | Dark background; winds down almost to rest; has its video; possibly a different kit from the 1 Dec runs |

The 18:18 video is re-encoded from the 160 MB original to 17 MB, because
GitHub refuses files over 100 MB. It has the same 1811 frames, so frame
*k* is still row *k* of the data. For that run the tip thresholds were
loosened below the 0.10 the script recommends, and the tip's residual grows
with speed (4.6 px in the fastest quarter against 2.1 px in the slowest).

`dp_run_20261201_1700` was processed by an earlier version of the script,
before the filter that drops tip detections that jump. Its `theta2abs_rad`
picks up about six false whole turns near where link 2 passes behind
link 1. The positions are unaffected.

For reference, `sysidDP` on 17:29 alone gives equivalent pendulum lengths
of 0.151 m (link 1) and 0.096 m (link 2), and β = 0.107. On 18:18 alone it
gives 0.143 m, 0.106 m and β = 0.099, with 34% of the friction loss at the
pivot (39% and 22% from the two halves of the run).

## Output files

**Conventions:**
- **World frame** (`data`): origin at the pivot, x right, y up, in metres.
  If the rest zero was applied (`geom.zeroed`), the frame is rotated by the
  camera roll so −y is true gravity.
- **Angles:** radians from the downward vertical, positive toward +x,
  unwrapped through full turns.
- **Image pixels** (`*_px`): x right, y down, MATLAB 1-based.
- **Time:** seconds on the camera's own frame clock. The webcam driver's
  timestamps are off by up to 26 ms, so they aren't used. If a busy
  computer stalls frame delivery, the frames lost in the stall are counted
  from the clock on either side and placed by the stickers' motion; the
  run's printout says how many.

**`data` table** (also the `.csv`), one row per frame:

| Columns | Meaning |
|---|---|
| `t_s` | Time |
| `x1_m, y1_m, vx1_mps, vy1_mps` | Elbow axis position and velocity |
| `x2_m, y2_m, vx2_mps, vy2_mps` | Tip sticker position and velocity |
| `theta1_rad, omega1_radps` | Link 1 angle and rate |
| `theta2abs_rad, omega2abs_radps` | Link 2 absolute angle and rate |
| `theta2rel_rad, omega2rel_radps` | Link 2 relative to link 1 |

**Other variables in the `.mat`:**

| Variable | Contents |
|---|---|
| `geom` | Pivot (px), `L1_m`, `L2_m`, `pxPerM`, elbow-axis offset, camera roll, tip sticker offset, fit residuals |
| `raw` | Tracked pixels per frame for the red sticker, elbow axis and tip sticker; flags for hand-clicked and jump-filtered frames; the video file name |
| `shapeB` | Tip blob area and axes (px) |
| `cal` | Sampled sticker hues |
| `CFG` | Every setting used |

Rates come from a local quadratic fit over 5 samples. Positions and
velocities are rebuilt from the smoothed angles by rigid-link kinematics.
Gaps of up to 2 frames are bridged; longer gaps are NaN.

**Reading outside MATLAB.** `data` is a MATLAB `table` and some `CFG`
fields are MATLAB `string`s. SciPy can't decode those, so read the `.csv`
for the results. `geom`, `raw`, `cal` and `shapeB` load normally with
`scipy.io.loadmat(f, squeeze_me=True, struct_as_record=False)`.

## Checks

Run `runTests` in MATLAB from this folder. It runs `sysidDP` on one run
and on all the example runs together, with and without masses, including
the figures. It exports a short `animateDP` playback with video, and
code-checks every `.m` file. It also runs the retiming code from
`trackDoublePendulum.m` on the saved timestamps of a run whose frame
delivery stalled (2 Dec, 17:37), and checks that it finds the one lost
frame and where it belongs.
Live capture can't be tested without the camera, so record one real run
after any change to `trackDoublePendulum.m`.

The GitHub workflow in `.github/workflows/matlab.yml` runs `runTests` on
every push. In a private repository it needs a MATLAB batch licensing
token from MathWorks, saved as the repository secret `MLM_LICENSE_TOKEN`.
Until one is added, the job skips the MATLAB steps and says why.

## Known limits

- **θ₂ turn count:** it can slip by a whole turn where link 2 is hidden
  behind link 1 for several frames while moving fast. The script prints
  "TOO FAST FOR THE CAMERA" when link 2 turns more than 115° between frames.
- **Rolling shutter:** the C270 exposes its rows one after another, about
  41 µs per row. This isn't corrected, and accounts for roughly 1 px of
  link-2 length scatter at speed.
- **White backgrounds:** a smeared green dot washes out against white.
  More light shortens the exposure and helps.
- **Link 2 length reads short:** link 2 sits behind link 1. Unless the
  camera looks straight at the elbow, the two layers appear slightly
  shifted against each other, so the fitted elbow axis lands a few pixels
  off the elbow bolt. L2 then reads up to about 5% shorter than a ruler,
  and θ₂ is off by a degree or two at most. On 2 Dec 2026 the tracker gave
  0.120 m where the bolt centres in the video gave 0.1255 m.
