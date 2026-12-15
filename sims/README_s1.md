# S1: Sizing and vertical flight (1-D)

**Question:** can the coax pair lift 750 g with thrust/weight ≥ 1.7 at the end of the pack in Sabaneta?
How long can it hover? How much do altitude, battery sag and ground effect change things?

```
python -m sims.s1_sizing      # makes plots/s1/*.png and plots/s1/summary.json
pytest tests/test_s1.py       # sanity checks
```

## 1. Thrust map: how much push the props make

A prop pushes air down. Its thrust grows with the **square of rotor speed**, ω², and in proportion to **air density** ρ
(thinner air means less mass of air to push). A brushless motor's no-load speed is KV·V, so ω ∝ V and

    T_max(V, ρ) = k_coax · T1_ref · (V / V_ref)² · (ρ / ρ_ref)          (code: ThrustMap.t_max)

* `T1_ref` = 2100 gf: one EMAX 2807 at 16.8 V, sea level (`ρ_ref` = 1.225 kg/m³).
* `k_coax` = 1.6: two stacked props make about 1.6x one prop, not 2x, because the lower prop works in the upper prop's wash.
* In Sabaneta ρ/ρ_ref = 0.815 (20 C): **you lose 18.5 % of thrust just from altitude.**

Throttle: `T = u² · T_max` (code: `ThrustMap.thrust`). This "T ~ u²" is a stand-in until you measure a thrust curve.

**Power.** Momentum theory says the ideal power to make thrust T is T^1.5 / √(2ρA). We keep that shape and scale it from the
maker's full-throttle point (51.2 A at 16.8 V per motor), so the real motor/ESC losses stay in:

    P(T, ρ) = P_max_ref · (T / T_max_ref)^1.5 · √(ρ_ref / ρ)          (code: ThrustMap.power)
    I = P / V

## 2. Battery: why voltage sags

A LiPo behaves like an ideal voltage source OCV(SoC) (the resting voltage, read from a table vs state of charge) in series with a small
resistor R (10-20 mΩ). Current through R drops voltage (Ohm's law):

    V = OCV(SoC) − I · R          (code: Battery)

The motors draw power, not current, so I = P/V. Substituting: V² − OCV·V + P·R = 0, a quadratic, so
`V = (OCV + √(OCV² − 4PR)) / 2`. At full throttle the power itself depends on V, and we solve that one numerically (`Battery.full_throttle`).

State of charge goes down as charge leaves:

    dSoC/dt = −I / C          (C = 1.55 Ah = 5580 A·s)

*Meaning:* the rate the "fuel gauge" drops is the current divided by the tank size.
Flight time is the integral `t = C · ∫ dSoC / I(SoC)` from 20 % to 100 %: *add up how long each little slice of charge lasts at the current you draw then.*

## 3. Forces on the vehicle → F = m a → state equations

Take z up, z = 0 when standing on the legs. Forces along z:

* thrust `T = w² · T_max(V, ρ) · GE(z)` (up)
* weight `m g` (down), g = 9.776 m/s² in Sabaneta
* drag `D = ½ ρ CdA · v_z |v_z|` (opposes motion; the |v| keeps the sign right)

Newton's second law, ΣF = m a:

    m · z'' = T − m g − D

Motors can't change speed instantly. The rotor speed w (normalised 0..1) chases the command u with a **first-order lag**
of time constant τ (30-120 ms):

    w' = (u − w) / τ

*Meaning:* the rotor speeds up at a rate proportional to how far it still is from the command; after τ seconds it has
covered 63 % of the gap.

So the state is `y = [z, v_z, w, i_z, q]` and the computer integrates (code: `Hop.rhs`):

| derivative | equation | meaning in one sentence |
|---|---|---|
| z' | = v_z | height changes at the vertical speed |
| v_z' | = (T − m g − D)/m | speed changes at net force over mass |
| w' | = (u − w)/τ | rotor speed creeps toward the throttle command |
| i_z' | = z_ref − z | the integrator keeps adding up the height error so steady errors get removed |
| q' | = I | charge used grows at the battery current |

The floor: if z ≤ 0 and the net force points down, the floor pushes back and z'' = 0.

## 4. Ground effect

Near the floor the prop wash hits the floor and the prop gets "free" extra thrust. Cheeseman-Bennett:

    T_in / T_out = 1 / (1 − (R / 4z)²)          (code: ground_effect_ratio)

with z the prop-disc height and R the prop radius. **Warning:** at z/R = 0.25 the bracket is zero and the ratio becomes
infinite, so the formula can't be trusted right at its stated limit. The sim never evaluates it below z/R = 0.5 (ratio 1.33)
and holds it there. The lower prop sits 6 cm above the floor when landed (z/R = 0.67, ratio 1.16), so the clamp is never
actually reached in a normal landing; the test checks this.

## 5. Altitude controller

A PID on height with feed-forward of the planned acceleration:

    a_cmd = a_ref + Kp (z_ref − z) + Kd (v_ref − v_z) + Ki ∫(z_ref − z) dt
    T_cmd = m (g + a_cmd),      u = √(T_cmd / T_max(V, ρ))

Kp = 9, Kd = 5.4, Ki = 3 give a natural frequency of 3 rad/s and damping 0.9. Dividing by T_max(V) is what ArduPilot's battery voltage
compensation does: as the pack sags the throttle goes up so thrust stays the same.

The hop: smooth (minimum-jerk) climb to 1.0 m in 2 s, hover 3 s, smooth descent to 0.15 m in 3 s, then sink at 0.25 m/s until touchdown.

## Outputs (plots/s1)

| file | what it shows |
|---|---|
| `tw_vs_mass.png` | max T/W with sag, full and end of pack, 20 / 24 C, band = R 10-20 mΩ, the 1.7 line |
| `tw_limit_vs_derate.png` | how heavy it may be if the real thrust is lower than the maker × 1.6 model |
| `mass_budget.png`, `mass_budget.md` | component masses and what's left under 750 g |
| `hover_throttle_current.png` | hover throttle and current vs mass |
| `flight_time_vs_mass.png` | hover time to 80 % discharge: model vs parts-list current |
| `hop_motor_lag.png` | hop height, thrust and voltage for τ = 30 / 60 / 120 ms |
| `ground_effect.png` | ratio vs z/R and landing with / without ground effect |

## Derive it yourself

> 1. From ΣF = m a with thrust, weight and drag, show that in a steady hover u_hover = √(m g / T_max(V, ρ)), and compute it for 750 g at 16.6 V and ρ = 0.999 (answer ≈ 0.53).
> 2. Starting from V = OCV − I R and I = P / V, derive V = (OCV + √(OCV² − 4PR)) / 2. Why do we throw away the "−" root?
> 3. Solve w' = (u − w)/τ for a step in u from 0 to 1 and show w(τ) = 1 − e⁻¹ ≈ 0.63.
