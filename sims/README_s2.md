# S2: Planar control with the gimbal (2-D)

**Question:** can tilting the thrust with the gimbal steer the vehicle stably when the servos, the motors and the
camera tracking all lag? How much tracking latency is OK? What are good starting gains for a cascaded PID and an LQR?

```
python -m sims.s2_planar      # plots/s2/*.png and plots/s2/summary.json
pytest tests/test_s2.py
```

## 1. Geometry and symbols

We look at the vehicle from the side: x sideways, z up, and the pitch angle θ.

* `θ` (theta): body tilt from vertical; + leans the top toward +x.
* `δ` (delta): gimbal angle relative to the body. The pivot is a distance `l` **below** the centre of mass (CoM).
* `T`: thrust of the coax pair, pointing along the gimbaled motor axis.
* The thrust direction in the room is `φ = θ − δ` from vertical (code: `phi = th - dl`).

Sign convention: δ > 0 swings the bottom of the vehicle toward −x, which rotates it toward +θ. This is how a
rocket steers: to lean right you first push the tail left.

## 2. Forces and torque → F = m a and τ = I α

Break the thrust into room components with trig: horizontal `T sin φ`, vertical `T cos φ`. Add weight and drag:

    m x'' = T sin(θ − δ) − D_x + F_push
    m z'' = T cos(θ − δ) − m g − D_z

Torque about the CoM. The thrust acts at the pivot, distance l away. Only the part of the thrust *perpendicular*
to the body, `T sin δ`, has a lever arm, so torque = force × arm:

    I θ'' = T · l · sin δ

At δ = 10°, T = weight (7.33 N), l = 0.125 m: τ = 0.159 N·m, which is the brief's 0.16 N·m (checked in a test).

## 3. Actuators and sensors (why it's hard)

| piece | model | code |
|---|---|---|
| Servo PWM | the servo only gets a new command every 20 ms (50 Hz), held in between | `delta_held` in `simulate` |
| Servo motion | first-order lag τ_s (20-40 ms) **and** max slew 60°/0.1 s = 10.5 rad/s | `servo_rate` |
| Gimbal stop | command clipped to ±10° | `CascadedPID.inner`, `LQRController.inner` |
| Motors | thrust lags its command, `T' = (T_cmd − T)/τ_m` | `Plant.rhs` |
| Mocap | position/velocity seen `latency` seconds late (20-80 ms), only at 60-120 Hz, plus noise | `DelayLine`, `simulate` |
| IMU | θ and q fresh at 400 Hz (ArduPilot's inner loop uses the IMU, not the cameras) | `simulate` |

## 4. State equations (what the computer integrates)

State `s = [x, z, θ, v_x, v_z, q, δ, T]` (code columns `X, Z, TH, VX, VZ, Q, DL, TC`). RK4 at the 400 Hz inner-loop rate:

| derivative | equation | meaning |
|---|---|---|
| x' | = v_x | position changes at the velocity |
| z' | = v_z | same, vertically |
| θ' | = q | tilt changes at the pitch rate |
| v_x' | = (T sin(θ−δ) − D_x + F_push)/m | sideways speed changes at sideways force over mass |
| v_z' | = (T cos(θ−δ) − m g − D_z)/m | vertical speed changes at net vertical force over mass |
| q' | = T l sin δ / I | pitch rate changes at torque over inertia |
| δ' | = clip((δ_cmd − δ)/τ_s, ±ω_max) | the servo creeps toward its command, but no faster than its top speed |
| T' | = (T_cmd − T)/τ_m | thrust creeps toward its command |

## 5. Linearisation: the A and B matrices, line by line

Near hover, θ and δ are small, so sin(θ − δ) ≈ θ − δ, cos ≈ 1, sin δ ≈ δ, and T = m g + ΔT. Throw away products of small things.
States `[x, z, θ, v_x, v_z, q, ∫x, ∫z]`, inputs `[δ, ΔT]` (code: `linear_model`):

| row | equation | A entries | B entries | why |
|---|---|---|---|---|
| x' | v_x | A[0,3] = 1 | | definition of velocity |
| z' | v_z | A[1,4] = 1 | | definition of velocity |
| θ' | q | A[2,5] = 1 | | definition of pitch rate |
| v_x' | g θ − g δ | A[3,2] = g | B[3,0] = −g | (m g/m)(θ − δ): leaning tilts the thrust; the gimbal tilts it the *other* way at first |
| v_z' | ΔT/m | | B[4,1] = 1/m | extra thrust pushes up |
| q' | (m g l/I) δ | | B[5,0] = m g l / I | gimbal makes torque; = 152.7 rad/s² per rad here |
| ∫x' | x | A[6,0] = 1 | | integrator state, removes steady offsets |
| ∫z' | z | A[7,1] = 1 | | same, vertically |

The `−g` in B[3,0] is the "push the tail first" effect: right after δ moves, the vehicle accelerates slightly the wrong way.

## 6. Controllers

**Cascaded PID (ArduPilot-like, gains in physical units).** Outer loop on the PC at the tracking rate:
position error → velocity command (P = 0.8) → acceleration command (P = 2.0, I = 0.2) → tilt command
`θ_cmd = atan(a_x / (g + a_z))`, limited to 20°. Inner loop on the flight controller at 400 Hz with the IMU:
tilt error → pitch-rate command (P = 4.5) → angular-acceleration command (P = 15, I = 2) → gimbal angle from
`T l sin δ = I α` ⇒ `δ = asin(I α / (T l))`, using the *nominal* I and l (the controller doesn't know the true ones).
Thrust: `T = m (g + a_z) / cos θ`. To turn these into ArduPilot parameters you need the measured moment-per-PWM curve of the gimbal.

**LQR.** Bryson's rule: weight each state by 1/(largest acceptable value)², each input by 1/(largest acceptable input)²,
then `control.lqr(A, B, Q, R)` returns the gain K with `u = −K (s − s_ref)`. It runs at 400 Hz, using the latest
(delayed) mocap position/velocity and the fresh IMU tilt and rate. The position error is clipped to ±0.5 m (like ArduPilot's leash)
and the integrators only run inside that clip (anti-windup). Stock ArduPilot can't run this; it's a benchmark for a future custom inner loop.

*Retune on 2026-12-16:* a 0.25 m step overshot 21.6 %, because the slow integrator was too strong for small errors.
The largest acceptable position error in Bryson's rule went from 0.5 m to 0.35 m (`control.lqr_x_max`) and the
largest acceptable integrated error from 1.0 to 4.0 m·s (`control.lqr_ix_max`), i.e. a 16× weaker integral weight.
Now 0.25 / 0.5 / 1 / 2 m steps overshoot about 9 / 7 / 3 / 2 %. A test checks every step size against the 20 % spec.

## 7. Servo imperfections, trim torque and gusts (options added 2026-12-16, used by S4)

All are off by default, so the results above are unchanged (a test checks this bit for bit).

| option | model | physical meaning |
|---|---|---|
| `deadband` (radians) | the servo ignores a new command closer than deadband/2 to the one it holds | a cheap servo does not react to tiny pulse-width changes |
| `plant_kw=dict(backlash=b)` | gimbal angle `δ_g` only moves when the servo angle `δ` pushes it past ±b/2 (a "play" operator) | slack in the horn, linkage and gears |
| `plant_kw=dict(torque_bias=M)` | adds a constant M to `I θ'' = T l sin δ + M` | thrust line a few mm off the pivot, so the vehicle needs a trim gimbal angle |
| `gust_std`, `gust_tau` | `F_gust' = −F_gust/τ + σ √(2/τ) · noise` (Ornstein-Uhlenbeck) | room air pushes sideways with a random force of size σ that forgets itself over about τ seconds |
| `noise_pos`, `noise_vel` | per-run mocap noise | lets S4 sweep camera quality |
| `common_random=True` | every run in the batch gets the same random sequence | so differences between runs come from the swept parameter, not luck |


## Outputs (plots/s2)

| file | shows |
|---|---|
| `step_response.png` | 1 m sideways step at 1 m altitude, both controllers, with the ±10° gimbal stop |
| `push_recovery.png` | 2 N sideways push for 0.2 s |
| `latency_heatmap.png` | overshoot over tracking latency × servo lag at 60 Hz; line = max tolerated latency |
| `inertia_lever_map.png` | pass/fail and gimbal use over pitch inertia 4-12 g·m² and lever arm 8-16 cm, fixed gains |
| `gimbal_usage.png` | peak gimbal angle vs the 10° stop for the main scenarios |

## Derive it yourself

> 1. Draw the vehicle tilted by θ with the gimbal at δ. Using trig, show the thrust's horizontal component is T sin(θ − δ).
> 2. Show that the torque of the thrust about the CoM is T l sin δ (only the part of T perpendicular to the body counts).
> 3. Linearise v_x' = (T/m) sin(θ − δ) about hover (T = m g, small angles) to get v_x' = g θ − g δ. What does the −g δ term do in the first instant after a gimbal command?
