"""Locate normal and axial sign changes on displacement Hermite interpolants."""
import numpy as np
from scipy.optimize import brentq


def _crossings(start, end, d0, d1):
    # Normalized time. Reject intervals with a strict one-sided Bezier hull.
    controls = start, start+d0/3, end-d1/3, end
    if min(controls) > 0 or max(controls) < 0:
        return
    a = 2*(start-end)+d0+d1
    b = 3*(end-start)-2*d0-d1

    def value(z):
        return end if z == 1 else ((a*z+b)*z+d0)*z+start

    turns = sorted({float(r.real) for r in np.roots([3*a, 2*b, d0])
                    if r.imag == 0 and 0 < r.real < 1})
    # Ignore isolated tangencies strictly inside a step. An exact zero
    # saved at a knot belongs to the inactive branch of either spring.
    cuts = [0.] + [z for z in turns if value(z) != 0] + [1.]
    for left, right in zip(cuts, cuts[1:]):
        active = value(right) > 0
        if (value(left) > 0) != active:
            yield brentq(value, left, right), active


def locate(rows, B, normal, links):
    events = []
    previous = None
    for i, row in enumerate(rows):
        velocity = np.ravel(row["relative_velocity_m_s"])
        gap_rate = np.sum(normal*(B @ velocity).reshape(-1, 3), axis=1)
        current = {
            "contact": (-np.asarray(row["effective_gap_m"]), -gap_rate, "close", "open"),
            "tie": (row["tie_extension_m"], links.B @ velocity, "taut", "slack"),
        }
        t = row["time_s"]
        if previous is not None:
            dt = t-last
            for kind, (values, rates, on, off) in current.items():
                old, slopes = previous[kind][:2]
                for index, args in enumerate(zip(old, values, slopes*dt, rates*dt)):
                    for z, active in _crossings(*args):
                        events.append(dict(time_s=float(last+dt*z), interval=i-1,
                                           kind=kind, index=index, transition=on if active else off))
        previous, last = current, t
    return sorted(events, key=lambda e: e["time_s"])
