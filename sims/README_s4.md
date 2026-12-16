# S4: Parts specifications and robustness checks

**Question:** before buying anything, what number must each part meet? How much margin does the planned part
have? And which numbers can only a bench test give?

```
python -m sims.s4_specs      # plots/s4/*.png, plots/s4/summary.json and SPECS.md (the purchase table)
pytest tests/test_s4.py
```

S4 adds no new vehicle physics to the flying model. It reuses S1 (thrust, battery), S2 (planar flight with the gimbal) and
S3 (divert planning), pushes every uncertain number to its bad end, and turns the results into requirements.
The one new physics model is the load on the gimbal servo (section 3). Every number comes from `params.yaml`.
`SPECS.md` is written by the code, so it is always in step with the models.

## 1. Thrust: every corner, and a go / no-go test

S1 found that the thrust map `T_max = k_coax · T1_ref · (V/V_ref)² · ρ/ρ_ref` is the biggest unknown, mostly because of
the coax factor `k_coax` (1.3 to 1.7; 1.6 is the nominal value). S4 runs T/W at the end of the pack for every combination of
coax factor × pack resistance (10, 20 mΩ) × room temperature (20, 24 °C) (`thrust_corners`).

**Required maker-table thrust.** Thrust is proportional to the maker's single-motor number `T1`, so the largest mass that
still has T/W = 1.7 is also roughly proportional to `T1`. A motor rated `T1_req = T1 · m / m_limit` then just reaches
T/W = 1.7 at m = 750 g (`required_motor_thrust`). It's "roughly" because battery sag depends on current. A test checks
the result is within 1 %.

**Go / no-go.** `coax_min` finds, with `brentq`, the coax factor at which the 750 g limit is just met. `stand_pair_thrust` turns
that factor into what a thrust stand in Sabaneta should read for one coax pair at full throttle on a fresh pack. Buy one
pair, measure it, and only then buy the rest.

## 2. Electrical

| quantity | formula (code) | physical meaning |
|---|---|---|
| peak current | `Battery.full_throttle` solves `V = (OCV + √(OCV² − 4 P R))/2`, `I = P/V` at full pack, low R, 20 °C | the most current the wires, ESCs and connector ever carry |
| ESC rating | `1.25 × I_peak / 2`, but not below the maker's single-motor current | a bench run of one motor at full throttle must not overload it |
| C-rate | `I / capacity` | how hard the pack works compared with its size |
| max pack resistance | `brentq` on `T/W(R) − 1.7` | an old, puffed or cold pack has higher R and gives less thrust |
| lead voltage drop | `ΔV = I · 2 L r'` (+ and − leads, `r'` = ohm per metre) | volts lost in the wire never reach the motors |
| lead heating | `I² r'` per metre | power turned into heat in each metre of wire |
| servo supply (BEC) | `1.5 × (2 I_stall + I_electronics)` | both servos can stall at once at the gimbal stop |
| charge per flight | `q = ∫ I dt` (S1 hop state `q_used`) plus the idle time on the pad | the integral adds up the current over the flight: the total charge taken out of the pack |

## 3. Gimbal servo load (new physics)

The swinging part is two motors, two props and the mount: mass `m_g` (`torque_budget`). Four things push back on the servo.

**a) Inertia.** The moment of inertia about the pivot uses the parallel-axis theorem,
`J = m_g r_∥² + I_diam`. Here `r_∥` (`gimbal_com_offset`) is how far the assembly's CoM sits from the pivot along the motor
axis, and `I_diam` is the props' inertia about a diameter. The servo has to give the assembly an angular acceleration
`α ≈ δ'_peak / τ_servo + θ''_max`: reach the peak gimbal rate in one servo lag, plus follow the body's own pitch acceleration.
Torque = `J α` (τ = I α, Newton's law for rotation).

**b) Gyroscopic.** Each rotor carries angular momentum `H = I_p ω` (spin inertia × spin speed). The two rotors spin in opposite
directions, so their `H` cancel when the speeds are equal. Yaw control makes them differ by a fraction `s`
(`yaw_speed_split`), leaving `ΔH = I_p ω s`. Turning a spinning axis at rate `Ω = δ' + q` (gimbal rate + body pitch rate) needs
a torque `ΔH · Ω`. The derivative `dH/dt = Ω × H` is the rate at which the direction of the spin changes. This torque
acts about the *other* gimbal axis, so on a two-axis gimbal each servo feels the other one's motion. The budget adds it to
both as a conservative choice.

**c) CoM off the motor axis.** In flight, the only force on the vehicle apart from gravity is the thrust, along the
motor axis. The vehicle accelerates at `a = (T/m) t̂ + g`, so in the vehicle's own frame the "apparent gravity" is
`g − a = −(T/m) t̂`, which points straight along the motor axis. A CoM offset *along* the axis then gives no torque in flight.
A CoM offset *sideways* from it, `r_⊥` (`gimbal_com_lateral`), gives `m_g (T/m) r_⊥`. On the pad, real gravity acts
instead, giving `m_g g r_∥ sin δ` with the gimbal at its stop. The worst case takes the larger of the two.

**d) Thrust line off the pivot.** If the motor axis misses the pivot by `e` (`thrust_line_offset`), the thrust itself makes a
torque `T e`. This is also why S2's hover runs include a constant trim torque `m g e`.

**Nominal and worst case.** Nominal: hover thrust, PID rates, nominal offsets. Worst case: full throttle, the top of every
sweep, and the peak rates of the PID or of the LQR, all at once. A servo passes if the nominal load is ≤ 50 % of stall
(sustained use) **and** the worst peak is ≤ 80 % of stall (`stall_needed`).

**Linkage ratio `n`** (servo degrees per gimbal degree). It divides the torque at the servo by `n`, multiplies the speed the
servo must reach by `n`, and divides deadband and backlash, as seen at the gimbal, by `n` (`servo_table`). The build-tolerance
map (`tolerance_grid`) shows how far off the pivot the thrust line and the CoM may be before the MG90S is too weak.

## 4. Servo imperfections in hover

S2 got four new options, all off by default (see README_s2, section 7): **deadband** (the servo ignores tiny command changes),
**backlash** (slack: the gimbal only moves when the servo pushes it past ±b/2), the **trim torque** `m g e`, and **room gusts**.
A gust is a random sideways force that forgets itself over `τ` seconds: `F' = −F/τ + σ √(2/τ) · noise`. The derivative says
the force decays toward zero while random kicks keep it at about `σ`.

`hover_runs` hovers for 60 s and measures `x_RMS = √(mean of x²)` after the first 10 s. RMS is the "typical size" of the
wobble. Every cell of the deadband × backlash map sees **the same** gust and noise sequence (common random numbers), averaged
over 3 sequences, so a difference between cells comes from the servo, not from luck. Spec: x RMS ≤ 2 cm.

The gust size (0.02 N) is a guess (`to-measure`). With an ideal servo it already gives about 1.4–1.7 cm, so treat the
deadband limit as a comparison between servos rather than a promise.

## 5. Mocap camera spec

Two ways the flight controller can get velocity from camera positions (`mocap_grid`):

* **EKF-like** (ArduPilot fuses the IMU): velocity noise scales with position noise, `σ_v = 0.02 m/s × σ_p / 2 mm`.
* **Finite difference only:** `v = (x_k − x_{k−1}) · f` has noise `√2 σ_p f`. A low-pass filter with time constant `τ_f` averages
  about `2 f τ_f` samples, so `σ_v ≈ σ_p √(f / τ_f)`. A faster camera with the same position noise gives *noisier*
  velocity unless the filter is retuned.

`latency_spec` re-runs the 1 m step for 0–300 ms of latency at 60 Hz. The tighter design target is ≤ 5 % overshoot; the hard
limit is 20 %.

## 6. Divert envelope with worst-case thrust

`worst_accel_limits` gives S3's planner the thrust of the worst corner (coax 1.3, high R, 24 °C, end of pack). S4 then
recomputes the minimum time-to-go for 750 g and 950 g.

## Outputs (plots/s4 and SPECS.md)

| file | shows |
|---|---|
| `SPECS.md` | one row per part: requirement, planned part, verdict (PASS / MARGINAL / FAIL / MEASURE), how to check before buying |
| `tw_corners.png` | T/W and the 1.7-limit mass in all 12 thrust corners |
| `current_budget.png` | hover and peak currents vs ESC and connector ratings |
| `servo_torque_budget.png` | the four torque terms, and the stall torque needed per linkage ratio vs the MG90S |
| `gimbal_build_tolerance.png` | stall needed (PID) vs thrust-line and CoM offsets, 1:1 and 2:1 linkage |
| `servo_imperfections.png` | hover x RMS vs deadband × backlash, PID and LQR |
| `mocap_spec.png` | hover x RMS vs camera rate × noise (two velocity models), and overshoot vs latency |
| `envelope_worst_case.png` | minimum divert time-to-go with nominal vs worst thrust |

## What S4 cannot tell you

Every requirement is only as good as the numbers it rests on. These are marked `to-measure` in `params.yaml`: the coax
factor, pack resistance, servo deadband and backlash, gimbal CoM and thrust-line offsets, gust level, and mocap noise and
latency. Each SPECS row says how to measure its number. Re-run `python -m sims.s4_specs` after each measurement.

## Derive it yourself

> 1. **Parallel axis.** A point mass m at distance r from a pivot has I = m r². Use this to show that moving the motor
>    assembly's CoM 3 cm from the pivot adds m_g · (0.03)² to J. With m_g = 0.123 kg, how much is that?
> 2. **Apparent gravity.** Write the vehicle's acceleration as a = (T/m) t̂ + g (t̂ = unit vector along the motor axis).
>    Show that g − a points along t̂. Why does that mean a CoM offset *along* the motor axis puts no load on the servo in flight?
> 3. **Wire drop.** With 76 A flowing through 2 × 15 cm of AWG14 (0.00828 Ω/m), find the voltage drop and the heat per metre.
>    What fraction of 16 V is lost?
