"""Continuum heat and equilibrium defects on the three-rod trial."""
import argparse
import json

import numpy as np

from .axial_continuum import trial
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
    slack += 122000-400*product(mean, factor)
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


def study(hz=128, bath_K=.01, limit=.001, match=False):
    if not (0 <= bath_K <= .1 and 0 < limit <= 1):
        raise ValueError("expected bath increment 0 to 0.1 K and positive tube up to 1 K")
    r = trial(hz, bath_K, match)
    defect, slack, off, thermal = defects(r)
    margin = np.linalg.norm(H, axis=1)+400*321*BETA
    tip = r["face"]+r["tip"]+300
    tip_error = r["face_error"]+r["tip_error"]
    error = 0.
    rows, trace = [], []
    sup = 0.
    for i, d in enumerate(defect):
        f = r["force"][i:i+2]
        inactive = off[i] & (slack[i] > margin*GAIN*(d+TEMP*limit)+TEMP*limit)
        free = H[np.ix_(~inactive, ~inactive)]
        gain = 1/(np.linalg.eigvalsh(free)[0]-400*321*BETA) if free.size else 0.
        df = gain*(d+TEMP*limit)
        lo = np.maximum(0, f.min(axis=0)-df)
        hi = np.minimum(FMAX, f.max(axis=0)+df)
        bath = r["bath"][i]
        drive = np.maximum(abs(bath*np.exp(-BETA*lo)-tip[i:i+2].min(axis=0)),
                           abs(bath*np.exp(-BETA*hi)-tip[i:i+2].max(axis=0)))+tip_error[i]
        derivative = 100*drive+BETA*bath*(4000+100*hi)
        scale = np.where(inactive, 0., derivative).max()*gain/20000
        source = thermal[i]/20000+scale*d
        next_error = (error+source/hz)*np.exp(scale*TEMP/hz)
        if not next_error <= limit:
            break
        error = next_error
        # Maximum principle with true Robin coefficient >= 4000.
        radius = gain*(d+TEMP*error)
        sup = max(sup, (thermal[i]+np.where(inactive, 0., derivative).max()*radius)/4000)
        low = tip[i:i+2].min(axis=0)-tip_error[i]-sup
        high = tip[i:i+2].max(axis=0)+tip_error[i]+sup
        lower = slack[i]-margin*radius-TEMP*error
        state, speed = crossing(lower, f, radius, bath, low, high)
        append_run(trace, state, speed, i, hz)
        if i+1 in (5*hz, 6*hz, 7*hz, 8*hz, 9*hz, 10*hz):
            # At a knot no chord errors are needed. Charge the Robin series tail.
            v = f[1]
            g = H@v+122000-400*(300+r["mean"][i+1])*np.exp(BETA*v)
            residual = np.linalg.norm(np.where(v == 0, np.maximum(0, -g), abs(g)))+1e-7
            radius = gain*(residual+TEMP*error)
            rows.append(dict(time_s=(i+1)/hz, error_K=error, trial_N=v.tolist(),
                             radius_N=radius, right_slack_lower_nm=g[2]-margin[2]*radius
                             -TEMP*error-1e-7))
    return dict(match=match, hz=hz, bath_K=bath_K, limit_K=limit, snapshots=rows,
                right_trace=trace, unique_entry=unique(trace), max_field_error_K=sup,
                checked_s=(i+int(next_error <= limit))/hz)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hz", type=int, default=128)
    p.add_argument("--bath-K", type=float, default=.01)
    p.add_argument("--match", action="store_true")
    p.add_argument("--limit", type=float, default=.001)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
