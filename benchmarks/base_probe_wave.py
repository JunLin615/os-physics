"""Registered axial pulse: free-end echoes versus 3D tetrahedral probe histories."""
import argparse
import json

import numpy as np
from mpmath import mp

from os_physics.project import run
from .base_probe_mesh import case

TIMES_MS = [0, 1, 4, 7, 9, 12, 40]
ACC_TENTHS = [0, 6, -8, 0, 3, 0, 0]
EDGES_MS = [0, 4, 8, 17, 31]
TAU = .0017
INITIAL = -23e-9
TRAVEL = .005
LIMIT = 10e-9


def request(n, reduced=False):
    data = case([n, 2, 2], "")
    del data["acceleration_logs"]
    data.update(source="Synthetic axial echo holdout", mass_per_s=0., stiffness_s=0.,
                times_s=[t/1000 for t in TIMES_MS], base_m_s2=[[a/10, 0., 0.] for a in ACC_TENTHS])
    data["structure"]["materials"][0].update(E_Pa=1920000, nu=0.)
    data["relative_probes"]["side"].update(
        point_m=[.2, .073, .056], axis=[1., 0., 0.],
        windows_s=[[a/1000, b/1000] for a, b in zip(EDGES_MS, EDGES_MS[1:])],
        readout=dict(tau_s=TAU, initial_m=INITIAL))
    if reduced:
        data["count"] = 48
    return data


def echoes():
    """Filtered integral of base displacement and alternating free-end reflections."""
    ctx = mp.clone()
    ctx.dps = 50
    tau, travel, initial = (ctx.mpf(str(x)) for x in (TAU, TRAVEL, INITIAL))
    times = [ctx.mpf(t)/1000 for t in TIMES_MS]
    slopes = [ctx.mpf(b-a)/(10*(y-x)) for a, b, x, y in
              zip(ACC_TENTHS, ACC_TENTHS[1:], times, times[1:])]

    def base(t):
        result = ctx.zero
        for start, before, after in zip(times, [0]+slopes, slopes):
            s = t-start
            if s > 0:
                result += (after-before)*(s**4/24-tau*s**3/6+tau**2*s**2/2
                                          -tau**3*s-tau**4*ctx.expm1(-s/tau))
        return result

    def primitive(t):
        value = -base(t)-initial*tau*ctx.expm1(-t/tau)
        age = t-travel
        sign = 2
        while age > 0:
            value += sign*base(age)
            sign = -sign
            age -= 2*travel
        return value

    edges = [ctx.mpf(t)/1000 for t in EDGES_MS]
    return np.array([float((primitive(b)-primitive(a))/(b-a)) for a, b in zip(edges, edges[1:])])


def series(count=8192):
    """Independent fixed-free sine expansion including its analytic displacement tail."""
    if type(count) is not int or count < 1:
        raise ValueError("positive mode count required")
    index = np.arange(count)
    angle = np.pi*(index+.5)
    omega = angle/TRAVEL
    projection = -2*(-1.)**index/angle
    tail = 2*(abs(np.diff(ACC_TENTHS)).sum()/10)*TRAVEL**2/(np.pi**3*count**2)
    return filtered(omega, projection), float(tail)


def filtered(omega, projection):
    """Window means for signed modal coefficients under the registered drive."""
    times = np.array(TIMES_MS)/1000
    edges = np.array(EDGES_MS)/1000
    changes = np.diff(ACC_TENTHS)/10
    jumps = np.diff(changes/np.diff(times), prepend=0.)
    areas = INITIAL*TAU*(-np.expm1(-edges/TAU))
    for j, t in enumerate(edges):
        for start, jump in zip(times[:-1], jumps, strict=True):
            s = t-start
            if s > 0:
                # Lagged primitive of the ramp response (s-sin(omega*s)/omega)/omega².
                decay = np.exp(-s/TAU)
                cosine = (np.cos(omega*s)+omega*TAU*np.sin(omega*s)-decay)/(1+(omega*TAU)**2)
                ramp = s*s/2-TAU*s+TAU**2*(1-decay)
                areas[j] += jump*(projection @ ((ramp-(1-decay-cosine)/omega**2)/omega**2))
    return np.diff(areas)/np.diff(edges)


def solve(n, reduced):
    result = run(request(n, reduced), "base_history")
    points = result["relative_probes"]["side"]["candidates"]
    if len(points) != 1 or result["count"] != (48 if reduced else 27*n):
        raise ArithmeticError("unexpected projection or modal count")
    return np.array(points[0]["predicted_m"])


def study():
    exact = echoes()
    check, tail = series()
    verified = bool(np.max(abs(exact-check)) <= tail)
    rows = []
    for n in (6, 12, 24):
        row = dict(cells=[n, 2, 2], full_count=27*n)
        rows.append(row)
        results = {}
        for name, reduced in (("full", False), ("reduced", True)):
            try:
                values = solve(n, reduced)
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row[name] = dict(unresolved=str(exc))
                continue
            results[name] = values
            delta = values-exact
            row[name] = dict(means_m=values.tolist(), minus_echoes_m=delta.tolist(),
                             within=(abs(delta) <= LIMIT).tolist() if verified else None)
        if len(results) == 2:
            row["reduced_minus_full_m"] = (results["reduced"]-results["full"]).tolist()
    decisions = rows[1]["full"].get("within")
    return dict(edges_ms=EDGES_MS, limit_m=LIMIT, reduced_count=48, echoes_m=exact.tolist(),
                series_minus_echoes_m=(check-exact).tolist(), series_tail_m=tail,
                reference_checked=verified, rows=rows,
                primary_within=all(decisions) if decisions is not None else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, choices=[6, 12, 24])
    parser.add_argument("--reduced", action="store_true")
    args = parser.parse_args()
    if args.reduced and not args.emit:
        parser.error("--reduced requires --emit")
    print(json.dumps(request(args.emit, args.reduced) if args.emit else study(), allow_nan=False))
