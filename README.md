# lander-sim

Simulations for a guided coaxial lander with a thrust-vectoring gimbal (Sabaneta, Colombia, 1,550 m).
No hardware has been bought yet, so every number is a maker value or an estimate. They all live in `params.yaml`,
each with its unit, source and status (confirmed / estimate / to-measure / design-choice).

| sim | question | run | derivation |
|---|---|---|---|
| S1 | Does it lift 750 g at T/W ≥ 1.7 at end of pack? Flight time? Altitude, sag, ground effect? | `python -m sims.s1_sizing` | [sims/README_s1.md](sims/README_s1.md) |
| S2 | Can the gimbal steer it with real servo, motor and tracking lags? Starting PID/LQR gains? | `python -m sims.s2_planar` | [sims/README_s2.md](sims/README_s2.md) |
| S3 | Which mid-flight pad switches are possible at each time-to-go? | `python -m sims.s3_envelope` | [sims/README_s3.md](sims/README_s3.md) |

Results and hardware consequences: **[REPORT.md](REPORT.md)**.

## Setup (Linux, CPU only, no accounts)

```
python3 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
python run_all.py          # S1, S2, S3 in order, then the tests (~1 min)
pytest                     # tests only
```

## Layout

```
params.yaml            every physical number: value, unit, source, status
run_all.py             runs everything
sims/common/           params loader, atmosphere, thrust map, battery, actuators, plot style
sims/s1_sizing.py      S1: sizing + 1-D hop           (README_s1.md)
sims/s2_planar.py      S2: x-z-pitch control           (README_s2.md)
sims/s3_envelope.py    S3: divert reachability (cvxpy) (README_s3.md)
tests/                 sanity checks for each sim
plots/s1 s2 s3         generated figures + summary.json
AUTHORSHIP.md          who wrote which file
```

To change an assumption, edit `params.yaml` and rerun; nothing physical is hard-coded in the scripts.
Deliberately left for later: 6-DOF model, ArduPilot SITL, Gazebo, full Monte Carlo, TinyMPC on a microcontroller,
your own estimator, onboard pad-finding, the rover, and any measured hardware data.
