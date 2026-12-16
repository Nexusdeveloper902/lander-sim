# lander-sim: results (S1-S4), 15 Dec 2026, updated 16 Dec 2026

Everything here is simulated from maker data and estimates; no hardware has been measured. Numbers are for 750 g, Sabaneta (1,550 m), end of pack, unless stated. Reproduce with `python run_all.py` (~3 min on a CPU; 32 tests pass, plus 1 expected failure, explained below). **Per-part purchase specs: [SPECS.md](SPECS.md).**

## Answers

- **S1, sizing:** Yes, it lifts 750 g. Modelled T/W at end of pack (3.5 V/cell, with battery sag) is **2.27 at 20 C and 2.24 at 24 C**, against the 1.7 rule. Hover time to 80 % discharge is **5.7 min on the momentum-theory model, or 4.1 min if hover really draws the parts-list 19 A** (the model predicts 12-14 A). Altitude costs 18.5 % of thrust. Battery sag costs another ~11 % of end-of-pack T/W at 15 mΩ, and the 10-20 mΩ range moves that by ±3.5 %. Ground effect halves touchdown speed (0.26 → 0.13 m/s).
- **S2, gimbal control:** Yes, it is stable with realistic lags. The cascaded PID and the LQR both pass the 1 m step and a 2 N push with servo lag 10-70 ms and tracking latency up to **~190-230 ms** at 60 Hz. That is about 3x the expected 20-80 ms. Starting gains are in `params.yaml` (`control.pid_*`, `control.lqr_*`). LQR gives less drift after a push (17 vs 26 cm) but uses much more gimbal. *16 Dec:* the LQR was retuned because a 0.25 m step overshot 21.6 %. Steps of 0.25-2 m now overshoot ≤ 9 % (1 m: 3.2 %, 7.0° of gimbal), and it tolerates 190-260 ms. A new test checks every step size for both controllers.
- **S3, divert envelope:** A switch is reachable when time-to-go ≥ **0.60 s for 0.5 m, 0.87 s for 1 m, 1.24 s for 2 m, 1.38 s for 2.5 m** (750 g, 20° cone, floor-only). The tilt cone moves the envelope much more than mass: for a 2 m divert the minimum is 1.77 s at 10° and 1.00 s at 30°, but only 1.23 s at 650 g and 1.30 s at 950 g. When the S2 vehicle flies the optimal paths, LQR lands within 10 cm on every path with time-to-go > 1.72x the minimum. PID needs > 2.57x. With worst-case thrust (S4), a 2 m divert needs 1.30 s at 750 g and 1.40 s at 950 g (vs 1.24 s nominal).
- **S4, part specs (16 Dec):** every uncertain number is pushed to its bad end and turned into a requirement per part, with a verdict and a bench check (`SPECS.md`). **Nothing fails outright.** Four items are MARGINAL: the motors, the all-up mass, the gimbal servo torque, and (with LQR only) the servo speed. Five can only be settled by measuring: ESC choice, leads, BEC, servo play, and gimbal build tolerances.

## Hardware consequences

- **Does 750 g hold?** Yes, with margin. The T/W = 1.7 limit is ~960-1000 g. The 750 g cap still holds if real installed thrust is only **78 %** of the model (maker table × 1.6 coax × density). The estimated mass budget is 613 g, so **137 g is left** (`plots/s1/mass_budget.md`).
- **Are MG90S servos fast enough?** For the PID, yes: it needs 231°/s with a 2x margin, against ~600°/s. The LQR needs 589°/s with the same margin, so it has no spare speed. The LQR also goes unstable at 80 ms of servo lag, so keep the linkage stiff.
- **Are MG90S servos strong enough? (new, S4)** In normal flight the gimbal needs only 0.037 N·m (MG90S stall: 0.177). With everything at its worst at once (full throttle, 30 % coax speed split for yaw, thrust line 5 mm off the pivot), the servo is **at its limit with a 1:1 linkage**. Biggest term: the thrust line missing the pivot (T·e). **Design the linkage for 2:1**: it halves torque and halves deadband/backlash at the gimbal, and the PID still has 1.3x speed margin. Build tolerance with 2:1: thrust line and gimbal CoM within 5 mm of the pivot/axis. With 1:1 it is within 2 mm.
- **Electrical (new, S4):** ESC ≥ 51 A continuous each (the maker's single-motor full-throttle current; the flight peak × 1.25 is 48 A). Battery: real C ≥ 74C, and pack + leads ≤ 26 mΩ in the worst thrust corner. Leads: AWG14 or thicker, ≤ 15 cm. XT60 is fine (19 A hover, 76 A bursts < 1 s). Servo BEC ≥ 3 A. One pack gives ~27-36 short experiment flights, so 120 flights is ~5 charges.
- **Is ±10° of gimbal enough?** It is for the PID: the worst case in every scenario was ≤ 3.5° (35 %). The LQR uses 70 % on a 1 m step and fails (hits the stop) only when inertia ≥ 10 g·m² and the lever arm ≤ 9 cm (5 of 81 grid points). Either keep l ≥ 10 cm or detune the LQR.

## Measure first (bench tests, Feb-Apr 2027), ranked by how much they moved results

1. **Installed thrust curve of the coax pair at 1,550 m** (thrust stand with guards and gimbal fitted). The 1.6 coax factor and the maker table set the T/W limit (750 g vs ~980 g). **Go / no-go (S4): buy one motor pair first. It must give ≥ 1,784 gf at full throttle on a fresh pack at ~24 °C (coax factor ≥ 1.25); the model expects 2,274 gf.** Below that, 750 g is no longer safe at T/W 1.7.
2. **Hover current/power** (same stand plus a power meter). Model vs parts list is a 40 % gap, which means 4.1 vs 5.7 min.
3. **End-to-end tracking latency** (blink an LED, timestamp it in the camera and in the FC log). Overshoot grows quickly past ~120 ms, and the LQR becomes erratic past ~160 ms.
4. **Pitch inertia and CoM-pivot lever arm** (bifilar or compound pendulum, balance point). These decide whether the LQR fits inside ±10°.
5. **Servo step response through the linkage** (camera at 120 fps). The LQR fails at 80 ms.
6. **Servo deadband and backlash through the linkage** (S4): for PID hover wobble ≤ 2 cm RMS, deadband ≤ 0.5° and backlash ≤ 1° at the gimbal. A 2:1 linkage doubles both allowances. The LQR barely cares.
7. Lower priority: pack resistance (±3.5 % of T/W), motor spin-up τ (hop overshoot 0.4 → 2.2 cm), the LiPo OCV curve, and the room gust level (sets the 1.4-1.7 cm hover-wobble floor).

## Sanity checks that failed, and what I did about each

- **The T/W = 1.7 mass limit does not land near 750 g.** It lands at 956-1002 g. I checked it against an independent closed-form hand calculation (they agree to 1e-6) and kept `test_tw_limit_lands_near_750g` as a strict `xfail` with the explanation. This is a finding: the cap hides a ~22 % thrust derate, which is a sensible margin until the thrust stand says otherwise.
- **Ground effect:** Cheeseman-Bennett is infinite at z/R = 0.25 (the stated limit), so the sim never evaluates it below z/R = 0.5 (ratio 1.33). The landed prop sits at z/R = 0.67, so the hold is never reached.
- **S1 landing:** a velocity step in the landing reference gave 0.32 m/s at touchdown, faster than the 0.25 m/s commanded. I replaced it with a smooth blend.
- **S2:** gains close to the ArduPilot defaults gave 13 % overshoot and only ~100 ms of latency tolerance. I lowered POS_P to 0.8 and VEL_I to 0.2. The LQR integrator wound up during big moves, so it now integrates only inside the ±0.5 m error clip. "More latency never helps" holds strictly for push drift. For step overshoot, the first few tens of ms of latency improve it by < 0.4 percentage points, which is inside the test's 1-point tolerance.
- **S3:** the classic min-Σ‖u‖ cost produced paths that climb to the ceiling and drop (degenerate for a vehicle that can hover). I switched to battery energy, Σ σ^1.5, since P ∝ T^1.5, and it is still convex. The 15° approach cone I first added dominated the whole envelope, so the baseline is the brief's floor-only rule and the cone appears as an overlay (it adds ~0.5 s at 2 m). Lossless convexification broke (‖u‖ below idle thrust) in **2 of 754** cells at the envelope edge. The post-solve check caught both, and they are marked unreachable (red ×), not dropped. Minimum times beat the level-flight formula 2√(d/(g tan 20°)) because a descending vehicle can use more vertical thrust inside the cone. The level-flight test matches the formula within 1 %.
- **S4 (16 Dec):** (1) My first servo-load model put the gimbal's off-pivot weight at full g-load. On re-deriving it: in flight the "apparent gravity" points along the thrust axis. So only a *sideways* CoM offset loads the servo; an offset along the axis matters only on the pad. Fixed, with a test. (2) The first deadband and mocap maps were noisy (±0.3 cm between cells from random gusts alone). Every cell now sees the same random sequence, averaged over 3 sequences. (3) The worst case stacked two margins (all-worst peak *and* 50 % of stall). It is now ≤ 50 % of stall for normal loads and ≤ 80 % for the all-worst peak. (4) The ESC spec from the flight model (48 A) was below the maker's single-motor bench current (51.2 A). The spec now covers both.

## Portfolio plots (3-5)

1. `plots/s3/reachable_map.png`: the predicted envelope for the headline experiment.
2. `plots/s3/tracked_paths.png`: optimal paths flown by the lagged vehicle, landing error vs time margin (PID vs LQR).
3. `plots/s2/latency_heatmap.png`: tolerated latency vs servo lag.
4. `plots/s1/tw_vs_mass.png`: sizing with altitude and sag.
5. `plots/s3/example_paths_keepout.png`: keep-out avoidance vs a straight-line reposition.
6. `plots/s4/servo_torque_budget.png` or `plots/s4/gimbal_build_tolerance.png`: how a simulation turns into a part spec.

Dependencies: only the requested ones, plus `clarabel` pinned in `requirements.txt` (cvxpy's default conic solver, installed with it) so S3 solve times are reproducible (~4-6 ms per 2-D solve, ~6-8 ms per 3-D solve, depending on machine load).
