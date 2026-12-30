"""Seventh registered synthetic pulse. Test finite propagation before the first arrival."""
import argparse
import json
from math import sqrt

from mpmath import mp
import numpy as np
from scipy.linalg import expm

from os_physics.project import run
from .base_probe_mesh import case
from .base_probe_wave import LIMIT

TICKS = (0, 4, 11, 22, 37, 50)  # 100 microseconds
ACC = ((0, 13, -9, 7, 0, 0), (0, -8, 6, 12, 0, 0))  # tenths of m/s²
INITIAL_NM = (-42, 55)
EDGES = (0, 12, 29, 38, 42, 45)
TAU = .00018


def request(n=12, reduced=False):
    data = case([n, 2, 2], "")
    del data["acceleration_logs"]
    data.update(source="Synthetic pre-arrival observation", mass_per_s=0., stiffness_s=0.,
                times_s=[t/10000 for t in TICKS],
                base_m_s2=[[x/10, y/10, 0.] for x, y in zip(*ACC, strict=True)])
    data["structure"]["materials"][0].update(E_Pa=1920000, nu=.25)
    probe = data["relative_probes"].pop("side")
    for j, name in enumerate("xy"):
        data["relative_probes"][name] = dict(
            probe, point_m=[.2, .073, .056], axis=np.eye(3)[j].tolist(),
            windows_s=[[a/10000, b/10000] for a, b in zip(EDGES, EDGES[1:])],
            readout=dict(tau_s=TAU, initial_m=INITIAL_NM[j]*1e-9))
    if reduced:
        data["count"] = 48
    return data


def analytic(axis):
    """Integrate the lagged negative base displacement by shifted ramp superposition."""
    ctx = mp.clone()
    ctx.dps = 50
    tau = ctx.mpf(str(TAU))
    slopes = [ctx.mpf(b-a)*1000/(v-u) for a, b, u, v in
              zip(ACC[axis], ACC[axis][1:], TICKS, TICKS[1:])]

    def area(tick):
        value = -ctx.mpf(INITIAL_NM[axis])*tau*ctx.expm1(-tick/(10000*tau))/10**9
        for t, left, right in zip(TICKS, [0]+slopes, slopes):
            if tick > t:
                h = ctx.mpf(tick-t)/10000
                value -= (right-left)*(h**4/24-tau*h**3/6+tau**2*h**2/2
                                       -tau**3*h-tau**4*ctx.expm1(-h/tau))
        return value

    return [float(10000*(area(b)-area(a))/(b-a)) for a, b in zip(EDGES, EDGES[1:])]


def independent():
    """Direct state [integral, indication, position, velocity, acceleration, jerk]."""
    generator = np.diag(np.ones(5), 1)
    generator[1, 1:3] = [-1/TAU, -1/TAU]
    state = np.zeros((6, 2))
    state[1] = np.array(INITIAL_NM)*1e-9
    saved = [state[0].copy()]
    cuts = sorted(set(TICKS+EDGES))
    for a, b in zip(cuts, cuts[1:]):
        if a == EDGES[-1]:
            break
        h = (b-a)/10000
        start, end = np.array([np.interp([a, b], TICKS, drive) for drive in ACC]).T/10
        state[4:] = start, (end-start)/h
        state = expm(generator*h) @ state
        if b in EDGES:
            saved.append(state[0].copy())
    return np.diff(saved, axis=0)*10000/np.diff(EDGES)[:, None]


def study():
    speed = sqrt(1920000*(1-.25)/(1200*(1+.25)*(1-2*.25)))
    arrival = .2/speed
    reference = np.array([analytic(j) for j in range(2)]).T
    check = independent()-reference
    verified = bool(EDGES[-1]/10000 < arrival and np.max(abs(check)) <= 1e-16)
    rows = []
    for n, reduced in ((12, False), (6, False), (24, False), (12, True)):
        count = 48 if reduced else n*27
        row = dict(cells=[n, 2, 2], count=count)
        rows.append(row)
        try:
            output = run(request(n, reduced), "base_history")
            probes = [output["relative_probes"][axis]["candidates"] for axis in "xy"]
            if output["count"] != count or any(len(p) != 1 for p in probes):
                raise ArithmeticError("unexpected mode count or ambiguous projection")
            delta = np.array([p[0]["predicted_m"] for p in probes]).T-reference
            norms = np.linalg.norm(delta, axis=1)
            if not np.isfinite(norms).all():
                raise ArithmeticError("nonfinite displacement")
            row.update(minus_reference_m=delta.tolist(), norms_m=norms.tolist(),
                       within=(norms <= LIMIT).tolist() if verified else None)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    primary = rows[0].get("within")
    return dict(earliest_s=arrival, edges_s=[t/10000 for t in EDGES], limit_m=LIMIT,
                reference_m=reference.tolist(), check_minus_reference_m=check.tolist(),
                reference_checked=verified, rows=rows,
                primary_within=all(primary) if primary is not None else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    print(json.dumps(request() if parser.parse_args().emit else study(), allow_nan=False))
