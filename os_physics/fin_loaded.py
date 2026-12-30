"""Two-way distributed bead contacts on a transient one-dimensional fin."""
from math import isfinite

import numpy as np
from scipy.linalg import eigh
from scipy.special import hyp1f1


def _positive(x, *, zero=False):
    if type(x) not in (float, int) or not isfinite(x) or x < 0 or (x == 0 and not zero):
        raise ValueError("expected positive finite SI quantities, lead loss may be zero")
    return x


def _probe(length, edges, *, span_m, capacity_J_K, contact_W_K, lead_W_K):
    left, right = map(lambda v: _positive(v, zero=True), span_m)
    if not left < right <= length:
        raise ValueError("contact span must be ordered inside the rod")
    overlap = np.maximum(0., np.minimum(edges[1:], right)-np.maximum(edges[:-1], left))
    return (overlap/(right-left), _positive(capacity_J_K), _positive(contact_W_K),
            _positive(lead_W_K, zero=True))


def _array(x):
    a = np.asarray(x)
    if a.ndim != 1 or a.dtype.kind not in "iuf" or not np.isfinite(a).all():
        raise ValueError("expected finite numeric vector")
    return a.astype(float)


def solve(*, length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, cells, probes,
          times_s, power_W):
    """Start at ambient, hold left-end power on each interval, insulate the tip.

    axial_W_m_K is k*A. capacity_J_m_K and side_W_m_K are per metre.
    Each probe has span_m, capacity_J_K, contact_W_K and lead_W_K.
    All reported temperatures are excesses over a fixed ambient.
    """
    L, k, c, h = map(_positive, (length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K))
    if type(cells) is not int or cells < 1 or not isinstance(probes, list) or not probes:
        raise ValueError("need positive cell count and nonempty list of probe descriptions")
    times, power = map(_array, (times_s, power_W))
    steps = np.diff(times)
    if not len(steps) or times[0] != 0 or min(steps) <= 0 or len(power) != len(steps):
        raise ValueError("use increasing times starting at zero and one power per interval")
    dx = L/cells
    edges = np.linspace(0., L, cells+1)
    weights, bead, contact, lead = map(np.array, zip(*(
        _probe(L, edges, **p) for p in probes)))
    links = contact[:, None]*weights
    capacity = np.r_[np.full(cells, c*dx), bead]
    G = np.diag(np.r_[np.full(cells, h*dx), lead])
    # Each link contributes g*(T_cell-T_bead)^2 to the quadratic form.
    G[cells:, :cells] = -links
    G[:cells, cells:] = -links.T
    G[np.diag_indices(len(G))] += np.r_[links.sum(axis=0), links.sum(axis=1)]
    i = np.arange(cells-1)
    G[i, i+1] = G[i+1, i] = -k/dx
    G[i, i] += k/dx
    G[i+1, i+1] += k/dx
    rate, modes = eigh(G, np.diag(capacity))
    if rate[0] <= 0:
        raise ArithmeticError("could not resolve the slowest cooling mode")
    # Read only the rod mean, each contact average and each bead.
    observe = np.vstack([modes[:cells].mean(axis=0), weights@modes[:cells], modes[cells:]])
    state = np.zeros_like(rate)
    values = [observe@state]
    means = []
    for dt, watts in zip(steps, power):
        z = -rate*dt
        impulse = modes[0]*watts*dt
        phi = np.expm1(z)/z
        means.append(observe@(phi*state + .5*hyp1f1(1, 3, z)*impulse))
        state = np.exp(z)*state + phi*impulse
        values.append(observe@state)
    count = len(bead)
    rod, skin, sensor = np.split(np.asarray(values).T, [1, 1+count])
    mean, surface, reading = np.split(np.asarray(means).T, [1, 1+count])
    heat = contact[:, None]*(surface-reading)*steps
    wire = lead[:, None]*reading*steps
    lateral = h*L*mean[0]*steps
    stored = c*L*np.diff(rod[0])
    return dict(times_s=times.tolist(), rod_mean_K=rod[0].tolist(),
                rod_storage_J=stored.tolist(), side_J=lateral.tolist(),
                rod_residual_J=(power*steps-heat.sum(axis=0)-lateral-stored).tolist(),
                probes=[dict(surface_K=skin[j].tolist(), bead_K=sensor[j].tolist(),
                             exposure_K=reading[j].tolist(), contact_J=heat[j].tolist(),
                             lead_J=wire[j].tolist(),
                             residual_J=(heat[j]-wire[j]-bead[j]*np.diff(sensor[j])).tolist())
                        for j in range(count)])
