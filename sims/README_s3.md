# S3: Divert envelope (reachability)

**Question:** the vehicle is descending onto pad A in the 3 × 3 m net and the target switches to pad B.
With t_go seconds left, which pad switches are physically possible?

```
python -m sims.s3_envelope     # plots/s3/*.png and plots/s3/summary.json (~40 s)
pytest tests/test_s3.py
```

## 1. Model: a point mass with a steerable thrust

For path planning we forget about pitch and gimbal (S2 handles those) and treat the vehicle as a point of mass m
that can point its thrust anywhere inside a cone. Write the thrust as an acceleration `u = T/m` (a vector). Newton:

    r'' = u − g ẑ          (r = position vector, ẑ = straight up)

*Meaning:* the vehicle accelerates in the direction of the thrust, minus gravity pulling down.

Limits (from S1, at the **end** of the pack, 20 C, with 10 % kept back for yaw/attitude):

* `u_lo ≤ |u| ≤ u_hi`: thrust can't go below idle (8 % of max) or above max. For 750 g: 1.8 to 20.0 m/s².
* tilt cone: the thrust is at most 20° from vertical: `u_z ≥ |u| cos 20°`.
* floor `z ≥ 0`, ceiling `z ≤ 2.35 m`, net walls `|x|, |y| ≤ 1.35 m` (net minus the vehicle's 15 cm radius).
* land on pad B with zero velocity at exactly t_go: `r(t_go) = pad`, `v(t_go) = 0`.

Start state: the nominal plan is a smooth vertical min-jerk descent from 1.5 m onto pad A in 4 s. With t_go left the
vehicle is at the height and sinking speed of that plan. So a 0 m "divert" is always possible: just keep going.

## 2. Discretisation (turning it into algebra)

Split t_go into N = 40 steps of `dt = t_go/N` and hold u constant within each step (like a flight controller does).
Integrating `v' = u − g` and `r' = v` exactly over one step gives

    v[k+1] = v[k] + dt (u[k] − g ẑ)
    r[k+1] = r[k] + dt v[k] + ½ dt² (u[k] − g ẑ)

*Meaning:* velocity changes by acceleration × time; position changes by velocity × time plus the extra
½ a t² you pick up because the velocity changes during the step (the area of a triangle under the v-t graph).

## 3. The trick: lossless convexification

A convex problem has one valley, so a solver always finds the best answer, fast, or proves none exists.
`|u| ≤ u_hi` is convex (a ball), but `|u| ≥ u_lo` is **not** (a ball with a hole in it). Açıkmeşe's trick:
add a slack number σ per step and write

    |u[k]| ≤ σ[k],    u_lo ≤ σ[k] ≤ u_hi,    u_z[k] ≥ σ[k] cos(tilt)

That is convex. The theory (Açıkmeşe & Blackmore 2011; Malyuta et al. tutorial, arXiv 2106.09125) says that at the
optimum `|u| = σ`, so the hole is respected anyway ("lossless"). We don't take that on trust: `check_path` verifies it
for every solved path, and a path where it fails is marked unreachable.

**Cost:** electrical power ∝ T^1.5 (momentum theory, S1), so we minimise `Σ σ[k]^1.5`, i.e. battery energy.
(The classic "minimise Σ σ" was tried first: for a vehicle that can hover it gives weird paths that climb to the ceiling and drop,
because every path uses about the same Σ u_z; energy is the right cost for a battery.)

**Fixed time per solve.** Time of flight is fixed in each solve (that keeps the problem convex). To get the envelope
edge we bisect over t_go: the smallest t_go that is still feasible for each distance (`min_time`).

## 4. Keep-out zone (not convex either)

A pillar between start and pad (radius 20 cm + 15 cm vehicle). "Outside a circle" is not convex. For each node k we pick
a straight line tangent to the circle, facing a guessed path that bends left (or right), and require the node to be on
the far side: `n_k · p_k ≥ n_k · c + radius` (code: `solve_with_keepout`). Each line keeps that node out of the pillar, so
the answer is safe. We re-guess from the solution twice, **try both sides**, and keep the cheaper one. The fine-grid
check then makes sure the path doesn't clip the pillar *between* nodes.

## 5. Checks after every solve (`check_path`)

Thrust range, lossless (|u| = σ), tilt cone, floor and walls on a fine time grid (between nodes too), approach cone,
start and landing state, **re-integration of the dynamics without the solver**, and keep-out. Every grid cell gets one of:
`reachable`, `infeasible`, `check_failed` (solved but broke a check, drawn as a red ×), `solver_error`. Nothing is dropped.

## 6. Tracking by the S2 vehicle

20 random reachable paths are handed to the S2 simulator (gimbal, servo, motor and tracking lags, PID or LQR) as a
reference with feed-forward acceleration. After t_go the reference sinks at 0.25 m/s until touchdown, and we measure
`|x − pad|` at touchdown.

## Outputs (plots/s3)

| file | shows |
|---|---|
| `reachable_map.png` | reachable cells over divert 0-2.5 m × t_go 0.5-4 s, bisection edge, level-flight formula, 15° approach-cone edge |
| `reachable_mass_tilt.png` | same at 650 / 750 / 950 g and 10 / 20 / 30° |
| `example_paths_keepout.png` | 3-D optimal paths around the pillar, both sides, vs the straight line |
| `tracked_paths.png` | S2 vehicle flying 20 optimal paths; landing error vs time margin |
| `solve_times.png` | solve time per problem |

## Derive it yourself

> 1. Integrate v' = a (constant a) twice over a step of length dt to get r[k+1] = r[k] + v[k] dt + ½ a dt².
> 2. For a level, rest-to-rest move of distance d with |horizontal accel| ≤ g tan(tilt) (full speed-up then full slow-down), show the minimum time is t = 2 √(d / (g tan tilt)). Hint: each half covers d/2 = ½ a (t/2)².
> 3. Explain with a sketch why {u : |u| ≥ u_lo} is not convex but {(u, σ) : |u| ≤ σ, σ ≥ u_lo} is.
