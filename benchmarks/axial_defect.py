"""Three rods, cell ODE time error from a cubic trial and balance residuals."""

import argparse
import json
from math import comb

import numpy as np
from scipy.integrate import solve_ivp

from .axial_three import branches

BETA = 2e-7
K = 1 / (1 / 5e12 + 0.02 / 70e9) / 1e13
H = np.eye(3) / K + 2.5 + 10 * np.outer([-1, 0, 1], [-1, 0, 1])
# The 321 K branch check bounds both static iterates and true forces.
FMAX = np.sqrt(3) * K * 400 * 16
GAIN = K / (1 - K * 400 * 321 * BETA)
TEMP = 400 * np.exp(BETA * FMAX)
NODES = np.arange(4) / 3
INV = np.linalg.inv(
    np.array([comb(3, i) * NODES**i * (1 - NODES) ** (3 - i) for i in range(4)]).T
)
PRODUCT = np.array(
    [
        [
            [
                comb(3, i) * comb(3, j) / comb(6, k) if i + j == k else 0.0
                for j in range(4)
            ]
            for i in range(4)
        ]
        for k in range(7)
    ]
)


def mul(a, b):
    return np.einsum("kij,ic,jc->kc", PRODUCT, a, b)


def radial(x):
    return np.linalg.norm(np.abs(x).mean(axis=-1), axis=-1)


def mechanical(u, force, gap):
    """Static graph defect in nm, using linear Taylor models of exp(beta F)."""
    mean = 300 + u.mean(axis=2)
    centre = (force.max(axis=0) + force.min(axis=0)) / 2
    factor = np.exp(BETA * centre) * (1 + BETA * (force - centre))
    remainder = (
        0.5 * np.exp(BETA * force.max(axis=0)) * (BETA * np.ptp(force, axis=0) / 2) ** 2
    )
    slack = mul(force @ H, np.ones_like(force)) + gap - 400 * (mul(mean, factor) - 300)
    tail = 400 * np.max(abs(mean), axis=0) * remainder
    minimum = slack.min(axis=0) - tail
    off = force.max(axis=0) == 0
    defect = np.where(off, np.maximum(0, -minimum), np.max(abs(slack), axis=0) + tail)
    return np.linalg.norm(defect), minimum, off


def thermal(u, force, bath, dt):
    """Upper bounds on mean absolute residual per rod in K/s."""
    dx = 0.02 / u.shape[-1]
    h = 4000 + 100 * force
    rho = dx / 20
    # Elevate derivative degree two to degree three.
    a, b, c = 3 * np.diff(u, axis=0) / dt
    rate = np.stack([a, (a + 2 * b) / 3, (2 * b + c) / 3, c])
    rates = rate - 1e-5 / dx**2 * np.diff(
        np.pad(u, ((0, 0), (0, 0), (1, 1)), mode="edge"), n=2, axis=-1
    )
    mid = (force.max(axis=0) + force.min(axis=0)) / 2
    drive = bath * np.exp(-BETA * mid) * (1 - BETA * (force - mid)) - 300 - u[:, :, -1]
    tail = 0.5 * bath * (BETA * np.ptp(force, axis=0) / 2) ** 2
    tip = mul(rates[:, :, -1], 1 + rho * h) - mul(h, drive) / (1e6 * dx)
    tip_bound = (np.max(abs(tip), axis=0) + h.max(axis=0) * tail / (1e6 * dx)) / (
        1 + rho * h.min(axis=0)
    )
    return (np.max(abs(rates[:, :, :-1]), axis=0).sum(axis=1) + tip_bound) / u.shape[-1]


def bound(u, f, bath, dt, gap, error, limit):
    if np.min(f) < 0 or np.max(f) > FMAX:
        raise ArithmeticError("force outside trial box")
    residual, slack, off = mechanical(u, f, gap)
    df = GAIN * (residual + TEMP * limit)
    inactive = off & (
        slack > np.linalg.norm(H, axis=1) * df + TEMP * limit + 400 * 321 * BETA * df
    )
    # Remove inactive coordinates in BOTH variational inequalities.
    # The remaining principal compliance can be much larger than 1/K.
    active = ~inactive
    if np.any(active):
        compliance = np.linalg.eigvalsh(H[np.ix_(active, active)])[0]
        gain = 1 / (compliance - 400 * 321 * BETA)
    else:
        gain = 0.0
    df = gain * (residual + TEMP * limit)
    lo = np.maximum(0, f.min(axis=0) - df)
    hi = np.minimum(FMAX, f.max(axis=0) + df)
    # Evaluate flux mismatch at the trial tip. The true-coefficient
    # diffusion and Robin terms are contractive in each rod's L1 norm.
    drive = np.maximum(
        abs(bath * np.exp(-BETA * lo) - 300 - u[:, :, -1].min(axis=0)),
        abs(bath * np.exp(-BETA * hi) - 300 - u[:, :, -1].max(axis=0)),
    )
    rho = 0.02 / u.shape[-1] / 20
    sensitivity = 100 * drive / (1 + rho * (4000 + 100 * lo)) ** 2 + BETA * bath * (
        4000 + 100 * hi
    )
    scale = np.max(np.where(inactive, 0, sensitivity)) / 20000 * gain
    slope = scale * TEMP
    source = np.linalg.norm(thermal(u, f, bath, dt)) + scale * residual
    updated = (error + source * dt) * np.exp(slope * dt)
    return updated, slope, source


def incoming(u, f, bath, gap, error):
    """Classify the right rod. At any zero bound speed on the centre-only continuation."""
    defect, slack, _ = mechanical(u, f, gap)
    df = GAIN * (defect + TEMP * error)
    lower = (
        slack - np.linalg.norm(H, axis=1) * df - TEMP * error - 400 * 321 * BETA * df
    )
    if lower[2] > 0:
        return "open", None
    if f[:, 2].min() > df:
        return "loaded", None
    if lower[0] <= 0 or f[:, 1].min() <= df:
        return "uncertain", None
    n = u.shape[-1]
    rho = 0.02 / n / 20
    # At a right zero the right pressure vanishes and the middle remains loaded.
    right = 4000 / (1 + rho * 4000) * (bath[2] - 300 - u[:, 2, -1].max() - n * error)
    top = f[:, 1].max() + df
    bottom = f[:, 1].min() - df
    h = 4000 + 100 * top
    centre = (
        h
        / (1 + rho * h)
        * max(
            0.0, bath[1] * np.exp(-BETA * bottom) - 300 - u[:, 1, -1].min() + n * error
        )
    )
    coupling = H[2, 1] * np.exp(BETA * top) / (H[1, 1] - 400 * 321 * BETA)
    return "uncertain", 400 / 20000 * (right - coupling * centre)


def trace_step(trace, a, b, u, f, bath, gap, error, resolution):
    from os_physics._axial_intervals import _split

    stack = [(a, b, u, f)]
    splits = 0
    while stack:
        lo, hi, x, y = stack.pop()
        state, speed = incoming(x, y, bath, gap, error)
        mid = 0.5 * (lo + hi)
        if (
            state == "uncertain"
            and hi - lo > resolution
            and lo < mid < hi
            and splits < 2048
        ):
            xl, xr = _split(x)
            yl, yr = _split(y)
            stack.extend([(mid, hi, xr, yr), (lo, mid, xl, yl)])
            splits += 1
            continue
        if trace and trace[-1]["state"] == state:
            last = trace[-1]
            last["end_s"] = hi
            old = last["at_zero_lower_nm_s"]
            last["at_zero_lower_nm_s"] = (
                min(speed, old) if old is not None and speed is not None else None
            )
        else:
            trace.append(
                dict(start_s=lo, end_s=hi, state=state, at_zero_lower_nm_s=speed)
            )


def classify(trace):
    # A positive speed on every possible zero forces a unique entry,
    # provided a strictly loaded state has been reached.
    start = next((r["start_s"] for r in trace if r["state"] != "open"), None)
    end = next((r["start_s"] for r in trace if r["state"] == "loaded"), None)
    unique = end is not None and all(
        r["at_zero_lower_nm_s"] is not None and r["at_zero_lower_nm_s"] > 0
        for r in trace
        if r["state"] == "uncertain"
    )
    return dict(
        right_trace=trace,
        first_right_bracket_s=[start, end] if end is not None else None,
        unique_entry_on_checked_prefix=unique,
    )


def study(cells=8, rtol=1e-8, limit=0.001, gap_nm=0.0, bath_K=0.0, resolution=None):
    if (
        (resolution is not None and not 0 < resolution <= 1)
        or type(cells) is not int
        or cells < 2
        or not 1e-12 <= rtol <= 1e-3
        or not 0 < limit <= 1
        or not 0 <= gap_nm <= 10
        or not -0.1 <= bath_K <= 0.1
    ):
        raise ValueError("check trial and branch limits")
    signs, tangents, _ = branches()
    dx = 0.02 / cells
    gap = 2000 + gap_nm

    def recover(u):
        f = np.zeros(3)
        for _ in range(15):
            free = 400 * ((300 + u.mean(axis=1)) * np.exp(BETA * f) - 300) - gap
            branch = (signs @ free).min(axis=1).argmax()
            new = tangents[branch] @ free
            if max(abs(new - f)) < 1e-9:
                return new
            f = new
        raise ArithmeticError("trial iteration")

    def rhs(t, y):
        u = y.reshape(3, cells)
        force = recover(u)
        h = 4000 + 100 * force
        flux = h * (bath * np.exp(-BETA * force) - 300 - u[:, -1]) / (1 + dx * h / 20)
        return (
            np.diff(
                np.column_stack((np.zeros(3), 10 / dx * np.diff(u, axis=1), flux)),
                axis=1,
            )
            / (1e6 * dx)
        ).ravel()

    error = growth = source = 0.0
    state = np.zeros(3 * cells)
    out = []
    steps = 0
    trace = []
    for start, end in ((0, 6), (6, 7), (7, 10)):
        bath = (
            np.array([320.0, 315.0, 312.0] if start == 0 else [290.0, 315.0, 320.0])
            + bath_K
        )
        sol = solve_ivp(
            rhs,
            (start, end),
            state,
            method="Radau",
            rtol=rtol,
            atol=rtol * 0.001,
            dense_output=True,
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        for a, b in zip(sol.t, sol.t[1:]):
            dt = b - a
            samples = sol.sol(a + dt * NODES).T.reshape(4, 3, cells)
            u = (INV @ samples.reshape(4, -1)).reshape(samples.shape)
            f = np.maximum(0, INV @ np.array([recover(s) for s in samples]))
            error += radial(u[0] - state.reshape(3, cells))
            error, s, r = bound(u, f, bath, dt, gap, error, limit)
            steps += 1
            growth += s * dt
            source += r * dt
            state = u[-1].ravel()
            if error > limit:
                report = dict(unresolved_step_s=[a, b], previous=out)
                if resolution is not None:
                    report.update(classify(trace))
                return report
            if resolution is not None:
                trace_step(trace, a, b, u, f, bath, gap, error, resolution)
        # Single endpoint, excluding the rest of this last step.
        d, slack, _ = mechanical(
            np.repeat(u[-1:], 4, axis=0), np.repeat(f[-1:], 4, axis=0), gap
        )
        radius = GAIN * (d + TEMP * error)
        out.append(
            dict(
                time_s=end,
                steps=steps,
                error_K=error,
                integrated_source_K=source,
                growth_exponent=growth,
                trial_N=f[-1].tolist(),
                radius_N=radius,
                right_slack_lower_nm=slack[2]
                - np.linalg.norm(H[2]) * radius
                - TEMP * error
                - 400 * 321 * BETA * radius,
            )
        )
    report = dict(history=out)
    if resolution is not None:
        report.update(classify(trace))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=8)
    p.add_argument("--rtol", type=float, default=1e-8)
    p.add_argument("--limit", type=float, default=0.001)
    p.add_argument("--gap-nm", type=float, default=0.0)
    p.add_argument("--bath-K", type=float, default=0.0)
    p.add_argument("--resolution", type=float)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
