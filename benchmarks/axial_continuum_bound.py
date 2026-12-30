"""Continuum heat and equilibrium defects on the three-rod trial."""
import argparse
import json

import numpy as np

from .axial_branch import check
from .axial_events import record, events
from .axial_continuum import trial
from .axial_snapshot import classify
from .axial_defect import BETA, FMAX, GAIN, H, TEMP


def defects(r):
    def edge(x):
        return np.stack((x[:-1], x[1:]))

    def product(x, y):
        return np.stack((x[0]*y[0], (x[0]*y[1]+x[1]*y[0])/2, x[1]*y[1]))

    f = edge(r["force"])
    if f.min() < 0 or f.max() > FMAX:
        raise ArithmeticError("force trial outside branch")
    # Linear interpolation of exp on each force span.
    factor = np.exp(BETA*f)
    rem = (BETA*np.ptp(f, axis=0))**2/8
    mean = edge(300+r["mean"])
    slack = product(f@H, np.ones_like(f))
    slack += 122000+r["gap_nm"]-400*product(mean, factor)
    err = 400*factor.max(axis=0)*(r["mean_error"]+rem*abs(mean).max(axis=0))
    minimum = slack.min(axis=0)-err
    off = f.max(axis=0) == 0
    static = np.where(off, np.maximum(0, -minimum), abs(slack).max(axis=0)+err)
    # Subtract detached Robin flux algebraically before bounding errors.
    bath = r["bath"]
    h = 4000+100*f
    w = np.stack((r["left"], r["right"]))
    heat = product(w, np.ones_like(w))-product(100*f, bath-300-edge(r["face"]))
    heat += product(np.broadcast_to(r["extra"], h.shape), r["switched"]-edge(r["jump_face"]))
    heat -= product(h, bath*np.expm1(-BETA*f)-edge(r["tip"]))
    thermal = (abs(heat).max(axis=0)+100*f.max(axis=0)*r["start_error"]
               +abs(100*f-r["extra"]).max(axis=0)*r["jump_error"]
               +h.max(axis=0)*(r["tip_error"]+bath*rem))
    return np.linalg.norm(static, axis=1), minimum, off, np.linalg.norm(thermal, axis=1)


def crossing(lower, force, radius, bath, low_tip, high_tip):
    """Minimum right entry speed at possible zeros, centre-only continuation."""
    if lower[2] > 0:
        return "open", None
    if force[:, 2].min() > radius:
        return "loaded", None
    if lower[0] <= 0 or force[:, 1].min() <= radius:
        return "uncertain", None
    bottom = force[:, 1].min()-radius
    top = force[:, 1].max()+radius
    right = 4000*(bath[2]-high_tip[2])
    centre = (4000+100*top)*max(0., bath[1]*np.exp(-BETA*bottom)-low_tip[1])
    coupling = H[2, 1]*np.exp(BETA*top)/(H[1, 1]-400*321*BETA)
    return "uncertain", 400/20000*(right-coupling*centre)


def append_run(trace, state, speed, index, hz):
    if trace and state == trace[-1]["state"]:
        row = trace[-1]
        row["end_s"] = (index+1)/hz
        previous = row["entry_lower_nm_s"]
        row["entry_lower_nm_s"] = (min(speed, previous)
                                   if previous is not None and speed is not None else None)
    else:
        trace.append(dict(start_s=index/hz, end_s=(index+1)/hz, state=state,
                          entry_lower_nm_s=speed))


def unique(trace):
    """Strict opening and loading at the ends plus positive speed at every zero."""
    return bool(trace and trace[0]["state"] == "open" and trace[-1]["state"] == "loaded"
                and all((r["entry_lower_nm_s"] or 0) > 0 for r in trace
                        if r["state"] == "uncertain"))


def vertices(r, hz, match, bath, gap, band, slope, independent):
    from .axial_continuum import rebuild

    if not band and not independent:
        return [r]
    family = []
    for db in ([-band, band] if band else [0.]):
        v = rebuild(hz, bath+db, gap+slope*db, match, r["force"], r["left"], r["right"],
                    r["tip"], r["tip_error"])
        for dg in ([-independent, independent] if independent else [0.]):
            family.append(dict(v, gap_nm=v["gap_nm"]+dg))
    return family


def increment(force, radius):
    """Integrate the linear trial plus/minus a box on a unit time step."""
    a, b = force-radius
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    lower = np.maximum(0., (a+b)/2)
    crosses = (lo < 0) & (hi > 0)
    lower[crosses] = .5*hi[crosses]**2/(hi[crosses]-lo[crosses])
    return np.column_stack((lower, force.mean(axis=0)+radius))


def study(hz=128, bath_K=.01, limit=.001, match=False, *, gap_nm=0., band_K=0.,
          slope_nm_K=0., independent_nm=0., adaptive=False, shape_nm=None, capture=None):
    """One common bath error, a correlated gap change and a separate gap offset."""
    if not (0 <= band_K and 0 <= bath_K-band_K and bath_K+band_K <= .1 and 0 < limit <= 1):
        raise ValueError("bath increments from 0 through 0.1 K and positive tube up to 1 K required")
    width = abs(slope_nm_K)*band_K+independent_nm
    shapes = np.asarray([[0., 0., 0.]] if shape_nm is None else shape_nm, float)
    if (shapes.ndim != 2 or shapes.shape[1] != 3 or not len(shapes)
            or not np.isfinite(shapes).all()):
        raise ValueError("provide one or more three-rod geometry offsets")
    if not (0 <= independent_nm and width <= gap_nm+shapes.min()
            and gap_nm+shapes.max() <= 100-width):
        raise ValueError("all rod gap increments must stay between 0 and 100 nm")
    anchor = shapes.mean(axis=0)
    centre = gap_nm+anchor
    r = trial(hz, bath_K, match, centre)
    base = vertices(r, hz, match, bath_K, centre, band_K, slope_nm_K, independent_nm)
    family = [dict(v, gap_nm=v["gap_nm"]+(offset-anchor)) for v in base for offset in shapes]
    checks = [defects(v) for v in family]
    defect = np.maximum.reduce([c[0] for c in checks])
    slack = np.minimum.reduce([c[1] for c in checks])
    off = checks[0][2]
    thermal = np.maximum.reduce([c[3] for c in checks])
    margin = np.linalg.norm(H, axis=1)+400*321*BETA
    tips = np.array([v["face"]+v["tip"]+300 for v in family])
    edges = np.maximum.reduce([v["face_error"]+v["tip_error"] for v in family])
    tip_min = tips.min(axis=0)
    tip_max = tips.max(axis=0)
    low_tip = np.minimum(tip_min[:-1], tip_min[1:])-edges
    high_tip = np.maximum(tip_max[:-1], tip_max[1:])+edges
    error = 0.
    rows, trace = [], []
    traces = [[], [], []]
    sup = largest = 0.
    checked = retries = 0
    impulse = np.zeros((3, 2))
    for i, d in enumerate(defect):
        f = r["force"][i:i+2]
        # A failed small tube proves nothing. Recompute the complete
        # step on a larger trial tube, up to the caller's original limit.
        tube = min(limit, max(1.02*error, error+2*thermal[i]/(20000*hz), 1e-12)) if adaptive else limit
        for attempt in range(5):
            inactive = off[i] & (slack[i] > margin*GAIN*(d+TEMP*tube)+TEMP*tube)
            free = H[np.ix_(~inactive, ~inactive)]
            gain = 1/(np.linalg.eigvalsh(free)[0]-400*321*BETA) if free.size else 0.
            df = gain*(d+TEMP*tube)
            lo = np.maximum(0, f.min(axis=0)-df)
            hi = np.minimum(FMAX, f.max(axis=0)+df)
            bath = r["bath"][i]
            drive = np.maximum(abs((bath+band_K)*np.exp(-BETA*lo)-low_tip[i]),
                               abs((bath-band_K)*np.exp(-BETA*hi)-high_tip[i]))
            derivative = 100*drive+BETA*(bath+band_K)*(4000+100*hi)
            scale = np.where(inactive, 0., derivative).max()*gain/20000
            source = thermal[i]/20000+scale*d
            next_error = (error+source/hz)*np.exp(scale*TEMP/hz)
            if next_error <= tube or tube == limit:
                break
            tube = limit if attempt == 3 else min(limit, 1.1*next_error)
            retries += 1
        if not next_error <= tube:
            break
        checked = i+1
        largest = max(largest, tube)
        error = next_error
        # Maximum principle with true Robin coefficient >= 4000.
        radius = gain*(d+TEMP*error)
        sup = max(sup, (thermal[i]+np.where(inactive, 0., derivative).max()*radius)/4000)
        low = low_tip[i]-sup
        high = high_tip[i]+sup
        lower = slack[i]-margin*radius-TEMP*error
        if capture is not None:
            capture.append((f.copy(), radius))
        step = increment(f, radius)
        step[inactive | (lower > 0)] = 0.
        impulse += step/hz
        state, speed = crossing(lower, f, radius, bath+[0., band_K, -band_K], low, high)
        append_run(trace, state, speed, i, hz)
        record(traces, f, radius, lower, bath, band_K, low, high, i, hz)
        if i+1 in (5*hz, 6*hz, 7*hz, 8*hz, 9*hz, 10*hz):
            # At a knot no chord errors are needed. Charge the Robin series tail.
            v = f[1]
            g = np.array([H@v+122000+x["gap_nm"]-400*(300+x["mean"][i+1])*np.exp(BETA*v)
                          for x in family])
            residual = np.linalg.norm(np.where(v == 0, np.maximum(0, -g), abs(g)), axis=1).max()+1e-7
            radius = gain*(residual+TEMP*error)
            static = classify(v, [300+x["mean"][i+1] for x in family],
                              [x["gap_nm"] for x in family], error+2e-10)
            rows.append(dict(static=static, impulse_N_s=impulse.tolist(), time_s=(i+1)/hz, error_K=error, trial_N=v.tolist(),
                             radius_N=radius, right_slack_lower_nm=g[:, 2].min()-margin[2]*radius
                             -TEMP*error-1e-7))
    return dict(branch=check(), shape_nm=shapes.tolist(), gap_nm=gap_nm, band_K=band_K, slope_nm_K=slope_nm_K, independent_nm=independent_nm,
                match=match, hz=hz, bath_K=bath_K, limit_K=limit, snapshots=rows,
                events_on_prefix=[events(t) for t in traces],
                right_trace=trace, unique_entry=unique(trace), max_field_error_K=sup,
                adaptive=adaptive, retries=retries, largest_tube_K=largest,
                checked_s=checked/hz, checked_impulse_N_s=impulse.tolist())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hz", type=int, default=128)
    p.add_argument("--bath-K", type=float, default=.01)
    p.add_argument("--adaptive", action="store_true")
    p.add_argument("--match", action="store_true")
    p.add_argument("--band-K", type=float, default=0.)
    p.add_argument("--gap-nm", type=float, default=0.)
    p.add_argument("--slope-nm-K", type=float, default=0.)
    p.add_argument("--independent-nm", type=float, default=0.)
    p.add_argument("--shape-nm", nargs=3, type=float, action="append")
    p.add_argument("--limit", type=float, default=.001)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
