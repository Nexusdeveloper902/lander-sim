"""Actuator and sensor building blocks shared by the sims.

All functions work on numpy arrays so many simulations can run side by side
(one row per simulation). Symbols match the S2 README.

    first_order_rate(x, x_cmd, tau)        dx/dt = (x_cmd - x) / tau          (lag)
    servo_rate(delta, delta_cmd, tau, w)   same, but |d delta/dt| <= w         (rate limit)
    ZeroOrderHold                          holds a command between updates (50 Hz servo PWM)
    DelayLine                              returns what a signal was `latency` seconds ago
"""
import numpy as np

from .params import P


def first_order_rate(x, x_cmd, tau):
    """Time derivative of a first-order lag. tau = 0 is not allowed here (handle 'ideal' outside)."""
    return (x_cmd - x) / tau


def servo_rate(delta, delta_cmd, tau, rate_max):
    """Servo: first-order lag toward the command, but never faster than rate_max [rad/s]."""
    return np.clip((delta_cmd - delta) / tau, -rate_max, rate_max)


def servo_rate_max(speed_s_per_60deg=None):
    """MG90S slew rate in rad/s from the datasheet 's per 60 deg' figure."""
    s = P("gimbal.servo_speed") if speed_s_per_60deg is None else speed_s_per_60deg
    return np.deg2rad(60.0) / s


class ZeroOrderHold:
    """Updates its output only every `period` seconds (per row), else holds."""

    def __init__(self, n, period, x0):
        self.period = np.broadcast_to(np.asarray(period, float), (n,)).copy()
        self.next_t = np.zeros(n)
        self.out = np.array(x0, dtype=float).copy()

    def update(self, t, x_new):
        due = t + 1e-12 >= self.next_t
        self.out = np.where(due, x_new, self.out)
        self.next_t = np.where(due, self.next_t + self.period, self.next_t)
        return self.out, due


class DelayLine:
    """Ring buffer of the true state at every inner-loop step.

    read(k, delay_steps) gives the stored value from step k - delay_steps (per row),
    clamped to step 0 at the start of the run.
    """

    def __init__(self, n_rows, n_cols, max_delay_steps):
        self.size = int(max_delay_steps) + 2
        self.buf = np.zeros((self.size, n_rows, n_cols))
        self.rows = np.arange(n_rows)

    def push(self, k, x):
        if k == 0:
            self.buf[:] = x          # before t = 0 the vehicle sat at its initial state
        self.buf[k % self.size] = x

    def read(self, k, delay_steps):
        idx = np.maximum(k - delay_steps, 0) % self.size
        return self.buf[idx, self.rows]
