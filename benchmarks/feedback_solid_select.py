"""Unconstrained transient paths from a perturbed moving equilibrium."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from .feedback_solid_dual_clip import paired, symmetric_prism
from .feedback_solid_intersections import basis, release, scan
from .feedback_solid_trace_growth import transient_model


def integrate(initial, H, C, heat, duration, count, *, scales=(1., 1.), observe=None):
    """Exponential predictor and affine-source corrector with consistent capacity."""
    if not 0 < duration < np.inf or type(count) is not int or count < 1:
        raise ValueError("positive duration and count required")
    if len(scales) != 2 or not all(0 <= s < np.inf for s in scales):
        raise ValueError("two finite nonnegative power scales required")
    values, modes = eigh(H, C)
    if values[0] <= 0:
        raise ValueError("positive decay required")
    h = duration/count
    x = h*values
    phi = -np.expm1(-x)/x
    psi = (1-phi)/x
    small = x < 1e-4
    z = x[small]
    psi[small] = .5-z/6+z*z/24-z**3/120
    decay = np.exp(-x)
    current = initial.copy()
    inputs = np.zeros_like(initial)
    integral = np.zeros_like(initial)
    factors = np.linspace(*scales, count+1)
    for i in range(count):
        left = factors[i]*heat(current)
        modal = modes.T @ (C @ current)
        first = modes.T @ left
        predicted = decay*modal+h*phi*first
        right = factors[i+1]*heat(modes @ predicted)
        last = modes.T @ right
        updated = predicted+h*psi*(last-first)
        inputs += h*(left+right)/2
        # Integrate each modal ODE for the same affine interpolant.
        integral += modes @ ((modal-updated+h*(first+last)/2)/values)
        current = modes @ updated
        if observe is not None:
            observe(i+1, current.copy())
    stored = C @ (current-initial)
    rejected = H @ integral
    return current, dict(input_J=float(inputs.sum()), conduction_J=float(rejected.sum()),
                         storage_J=float(stored.sum()),
                         max_nodal_defect_J=float(abs(inputs-rejected-stored).max()))


def paths(result, index=1, amplitudes=(-.25, .25), skew=.05, duration=.002, counts=(32, 64)):
    if not np.isfinite([*amplitudes, skew]).all():
        raise ValueError("finite perturbations required")
    case = symmetric_prism(result["n"], result["depth"])
    states = sorted(result["candidates"], key=lambda r: r["peak_K"])
    if not 0 <= index < len(states):
        return dict(unresolved="requested peak rank missing")
    H, C, free, heat, _ = transient_model(result, case=case, lighting=paired(case))
    rises = np.array([state["temperature_K"] for state in states])[:, free]-300.
    center, _, odd = basis(np.array(case["structure"]["nodes_m"])[free])
    start = rises[index]
    if abs(heat(start)-H @ start).max() > 1e-9:
        return dict(unresolved="candidate heat imbalance")
    rows = []
    for amplitude in amplitudes:
        initial = start+amplitude*start/start[center]+skew*np.sqrt(2.)*odd.sum(axis=1)
        for count in counts:
            row = dict(amplitude_K=amplitude, steps=count)
            rows.append(row)
            try:
                final, info = integrate(initial, H, C, heat, duration, count)
                row.update(info, peak_K=float(300.+final.max()), midpoint_K=float(300.+final[center]),
                           odd_norm_K=float(np.linalg.norm(odd.T @ final)),
                           distance_K=abs(rises-final).max(axis=1).tolist(),
                           imbalance_W=float(abs(heat(final)-H @ final).max()),
                           free_rises_K=final.tolist())
            except (RuntimeError, ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
                row["unresolved"] = str(exc)
    return dict(index=index, duration_s=duration, skew_K=skew, free_nodes=free.tolist(),
                peaks_K=[r["peak_K"] for r in states], rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=6)
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--rises", type=float, nargs="+", default=[8., 9., 12., 13., 16., 17.])
    p.add_argument("--watts", type=float, default=2.8)
    p.add_argument("--index", type=int, default=1)
    p.add_argument("--duration", type=float, default=.002)
    p.add_argument("--counts", type=int, nargs="+", default=[32, 64])
    p.add_argument("--amplitudes", type=float, nargs="+", default=[-.25, .25])
    p.add_argument("--skew", type=float, default=.05)
    args = p.parse_args()
    result = release(scan(args.n, args.depth, args.order, args.rises), args.watts, skew=0.)
    result["paths"] = paths(result["released"], args.index, args.amplitudes, args.skew,
                            args.duration, args.counts)
    print(json.dumps(result, allow_nan=False))
