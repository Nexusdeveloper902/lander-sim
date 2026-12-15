# lander-sim: results (S1-S3), 15 Dec 2026

Everything here is simulated from maker data and estimates; no hardware has been measured. Numbers are for 750 g, Sabaneta (1,550 m), end of pack, unless stated. Reproduce with `python run_all.py` (~1 min on a CPU; 23 tests pass, plus 1 expected failure, explained below).

## Answers

- **S1, sizing:** Yes, it lifts 750 g. Modelled T/W at end of pack (3.5 V/cell, with battery sag) is **2.27 at 20 C and 2.24 at 24 C**, against the 1.7 rule. Hover time to 80 % discharge is **5.7 min on the momentum-theory model, or 4.1 min if hover really draws the parts-list 19 A** (the model predicts 12-14 A). Altitude costs 18.5 % of thrust. Battery sag costs another ~11 % of end-of-pack T/W at 15 mΩ, and the 10-20 mΩ range moves that by ±3.5 %. Ground effect halves touchdown speed (0.26 → 0.13 m/s).
- **S2, gimbal control:** Yes, it is stable with realistic lags. The cascaded PID and the LQR both pass the 1 m step and a 2 N push with servo lag 10-70 ms and tracking latency up to **~190-230 ms** at 60 Hz. That is about 3x the expected 20-80 ms. Starting gains are in `params.yaml` (`control.pid_*`, `control.lqr_*`). LQR gives less drift after a push (17 vs 26 cm) but uses much more gimbal.
- **S3, divert envelope:** A switch is reachable when time-to-go ≥ **0.60 s for 0.5 m, 0.87 s for 1 m, 1.24 s for 2 m, 1.38 s for 2.5 m** (750 g, 20° cone, floor-only). The tilt cone moves the envelope much more than mass: for a 2 m divert the minimum is 1.77 s at 10° and 1.00 s at 30°, but only 1.23 s at 650 g and 1.30 s at 950 g. When the S2 vehicle flies the optimal paths, LQR lands within 10 cm on every path with time-to-go > 1.72x the minimum. PID needs > 2.57x.

## Hardware consequences

- **Does 750 g hold?** Yes, with margin. The T/W = 1.7 limit is ~960-1000 g. The 750 g cap still holds if real installed thrust is only **78 %** of the model (maker table × 1.6 coax × density). The estimated mass budget is 613 g, so **137 g is left** (`plots/s1/mass_budget.md`).
- **Are MG90S servos fast enough?** Yes. Peak gimbal slew is 116°/s (PID) and 294°/s (LQR), against the servo's ~600°/s. The PID barely notices 10-80 ms of servo lag. The LQR goes unstable at 80 ms, so keep the linkage stiff.
- **Is ±10° of gimbal enough?** It is for the PID: the worst case in every scenario was ≤ 3.5° (35 %). The LQR uses 73 % on a 1 m step and hits the stop when inertia ≥ 10 g·m² and the lever arm ≤ 10 cm. Either keep l ≥ 10 cm or detune the LQR.

## Measure first (bench tests, Feb-Apr 2027), ranked by how much they moved results

1. **Installed thrust curve of the coax pair at 1,550 m** (thrust stand with guards and gimbal fitted). The 1.6 coax factor and the maker table set the T/W limit (750 g vs ~980 g).
2. **Hover current/power** (same stand plus a power meter). Model vs parts list is a 40 % gap, which means 4.1 vs 5.7 min.
3. **End-to-end tracking latency** (blink an LED, timestamp it in the camera and in the FC log). Overshoot grows quickly past ~120 ms, and the LQR becomes erratic past ~160 ms.
4. **Pitch inertia and CoM-pivot lever arm** (bifilar or compound pendulum, balance point). These decide whether the LQR fits inside ±10°.
5. **Servo step response through the linkage** (camera at 120 fps). The LQR fails at 80 ms.
6. Lower priority: pack resistance (±3.5 % of T/W), motor spin-up τ (hop overshoot 0.4 → 2.2 cm), and the LiPo OCV curve.

## Sanity checks that failed, and what I did about each

- **The T/W = 1.7 mass limit does not land near 750 g.** It lands at 956-1002 g. I checked it against an independent closed-form hand calculation (they agree to 1e-6) and kept `test_tw_limit_lands_near_750g` as a strict `xfail` with the explanation. This is a finding: the cap hides a ~22 % thrust derate, which is a sensible margin until the thrust stand says otherwise.
- **Ground effect:** Cheeseman-Bennett is infinite at z/R = 0.25 (the stated limit), so the sim never evaluates it below z/R = 0.5 (ratio 1.33). The landed prop sits at z/R = 0.67, so the hold is never reached.
- **S1 landing:** a velocity step in the landing reference gave 0.32 m/s at touchdown, faster than the 0.25 m/s commanded. I replaced it with a smooth blend.
- **S2:** gains close to the ArduPilot defaults gave 13 % overshoot and only ~100 ms of latency tolerance. I lowered POS_P to 0.8 and VEL_I to 0.2. The LQR integrator wound up during big moves, so it now integrates only inside the ±0.5 m error clip. "More latency never helps" holds strictly for push drift. For step overshoot, the first few tens of ms of latency improve it by < 0.4 percentage points, which is inside the test's 1-point tolerance.
- **S3:** the classic min-Σ‖u‖ cost produced paths that climb to the ceiling and drop (degenerate for a vehicle that can hover). I switched to battery energy, Σ σ^1.5, since P ∝ T^1.5, and it is still convex. The 15° approach cone I first added dominated the whole envelope, so the baseline is the brief's floor-only rule and the cone appears as an overlay (it adds ~0.5 s at 2 m). Lossless convexification broke (‖u‖ below idle thrust) in **2 of 754** cells at the envelope edge. The post-solve check caught both, and they are marked unreachable (red ×), not dropped. Minimum times beat the level-flight formula 2√(d/(g tan 20°)) because a descending vehicle can use more vertical thrust inside the cone. The level-flight test matches the formula within 1 %.

## Portfolio plots (3-5)

1. `plots/s3/reachable_map.png`: the predicted envelope for the headline experiment.
2. `plots/s3/tracked_paths.png`: optimal paths flown by the lagged vehicle, landing error vs time margin (PID vs LQR).
3. `plots/s2/latency_heatmap.png`: tolerated latency vs servo lag.
4. `plots/s1/tw_vs_mass.png`: sizing with altitude and sag.
5. `plots/s3/example_paths_keepout.png`: keep-out avoidance vs a straight-line reposition.

Dependencies: only the requested ones, plus `clarabel` pinned in `requirements.txt` (cvxpy's default conic solver, installed with it) so S3 solve times are reproducible (~4.5 ms per 2-D solve, ~5.6 ms per 3-D solve).
