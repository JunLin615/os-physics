"""Peak aperture correction over the entire affine drive and z path."""
import json

import numpy as np
from scipy.linalg import eigh, expm

from .base_probe_aperture_knots import assemble, basis, paths
from .base_probe_aperture_rational import exact, expand
from .base_probe_gate_holdout import request


def samples(square, force, times, decay, tau, step_s):
    """Propagate from rest, using a constant transition on each linear ramp."""
    if not (step_s > 0 and tau > 0 and np.all(square > 0) and np.all(decay >= 0)
            and np.all(np.diff(times) > 0)):
        raise ValueError("positive step, lag, frequencies and durations, nonnegative damping required")
    n = len(square)
    op = np.zeros((n, 5, 5))
    op[:, 0, 1] = op[:, 1, 3] = op[:, 3, 4] = 1.
    op[:, 1, 0] = -square
    op[:, 1, 1] = -decay
    op[:, 2, 0] = 1/tau
    op[:, 2, 2] = -1/tau
    state = np.zeros((n, 5))
    yield times[0], state[:, 2]
    for a, b, f, g in zip(times[:-1], times[1:], force[:-1], force[1:], strict=True):
        count = int(np.ceil((b-a)/step_s))
        state[:, 3] = f
        state[:, 4] = (g-f)/(b-a)
        advance = expm(op*((b-a)/count))
        for t in np.linspace(a, b, count+1)[1:]:
            state = np.einsum("ijk,ik->ij", advance, state)
            yield t, state[:, 2]


def refine(values):
    """Bisect quartic Bernstein blocks along the physical aperture path."""
    rows = [values]
    for _ in range(4):
        rows.append((rows[-1][..., :-1]+rows[-1][..., 1:])*.5)
    left = np.stack([r[..., 0] for r in rows], axis=-1)
    right = np.stack([r[..., -1] for r in reversed(rows)], axis=-1)
    return np.stack([left, right], axis=-2).reshape(*values.shape[:-2], -1, 5)


def peak(times, controls, curvature, segments, levels=0):
    """Witness at a physical shift and upper estimate over all shifts."""
    values = controls.reshape(len(times), len(segments), 5)
    bound = curvature.reshape(len(segments), 5)*np.diff(times).max()**2/8
    for _ in range(levels):
        values, bound = refine(values), refine(bound)
        segments = [(p, q) for a, b in segments
                    for p, q in ((a, (a+b)/2), ((a+b)/2, b))]
    upper = (abs(values).max(axis=0)+bound).max()
    edges = values[:, :, ::4]
    i, j, k = np.unravel_index(abs(edges).argmax(), edges.shape)
    return dict(peak_pm=[float(abs(edges[i, j, k])), float(upper)],
                witness_s=float(times[i]), shift_mm=segments[j][k],
                signed_pm=float(edges[i, j, k]), temporal_pad_pm=float(bound.max()))


def study(step_s=2e-5):
    data = request(False)
    probe = data["relative_probes"]["side"]
    tau = probe["readout"]["tau_s"]
    knots = (25, 50, 50)
    segments = paths((25, 50, 75))
    mass, stiffness, load = assemble(basis(knots))
    square, vectors = eigh(stiffness, mass)
    drive = np.asarray(data["base_m_s2"])*[0., -1., 1.]
    force = -drive @ load.T @ vectors
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    rows = exact(knots, segments).reshape(len(segments), 9, -1)[:, :5]
    observation = expand(probe["axis"], rows.reshape(-1, 49)) @ vectors
    times, states = map(np.asarray, zip(*samples(square, force, data["times_s"], decay, tau, step_s)))
    variation = abs(force[0])+abs(np.diff(force, axis=0)).sum(axis=0)
    curvature = variation*np.minimum(1., 2/(tau*np.sqrt(square)))
    results = {}
    for hz in (0, 300, 1000):
        tail = np.sqrt(square) > 2*np.pi*hz
        proj = observation[:, tail]*1e12
        results[f"above_{hz}_Hz"] = dict(modes=int(tail.sum()), **peak(
            times, states[:, tail] @ proj.T, abs(proj) @ curvature[tail], segments, levels=3))
    return dict(samples=len(times), step_s=step_s, **results)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
