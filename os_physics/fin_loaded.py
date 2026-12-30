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


def _contact(length, edges, *, lead_capacity_J_K=0., lead_side_W_K=0.,
             lead_cells=None, **probe):
    core = _probe(length, edges, **probe)
    b = core[-1]
    mass = _positive(lead_capacity_J_K,zero=True)
    side = _positive(lead_side_W_K,zero=True)
    if (mass or side) and not b:
        raise ValueError("a distributed lead needs positive axial conductance")
    if mass:
        if type(lead_cells) is not int or lead_cells<1:
            raise ValueError("specify positive integer lead_cells for each massive lead")
    elif lead_cells is not None:
        raise ValueError("lead_cells requires nonzero lead_capacity_J_K")
    return core, (mass,side,lead_cells)


def _extend(G, capacity, cells, lead, wires):
    n = len(G)
    total = n+sum(count or 0 for _,_,count in wires)
    if total>n:
        G = np.pad(G,((0,total-n),(0,total-n)))
        capacity = np.pad(capacity,(0,total-n))
    spans = {}
    for j,(mass,side,count) in enumerate(wires):
        bead = cells+j
        b = lead[j]
        if mass:
            # Replace the static shunt with centre cells, half steps at ends.
            spans[j] = slice(n,n+count)
            capacity[n:n+count] = mass/count
            k = count*b
            G[bead,bead] += 2*k-b
            G[n,bead] = G[bead,n] = -2*k
            i = np.arange(n,n+count)
            G[i,i] = 2*k+side/count
            G[n,n] += k
            G[n+count-1,n+count-1] += k
            G[i[:-1],i[1:]] = G[i[1:],i[:-1]] = -k
            n += count
        elif side:
            z = np.sqrt(side/b)
            G[bead,bead] += b*(z/np.tanh(z)-1)
    return G,capacity,spans


def _powers(rows, count, steps):
    if rows is None:
        return None
    if not isinstance(rows,list) or len(rows)!=count:
        raise ValueError("supply one power history per bead")
    drives = np.stack([_array(r) for r in rows])
    if drives.shape!=(count,steps):
        raise ValueError("supply one bead power per interval")
    return drives


def solve(*, length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, cells, probes,
          times_s, power_W, bead_power_W=None):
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
    drives = _powers(bead_power_W,len(probes),len(steps))
    dx = L/cells
    edges = np.linspace(0., L, cells+1)
    cores,wires = zip(*(_contact(L,edges,**p) for p in probes))
    weights, bead, contact, lead = map(np.array, zip(*cores))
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
    G,capacity,spans = _extend(G,capacity,cells,lead,wires)
    rate, modes = eigh(G, np.diag(capacity))
    if rate[0] <= 0:
        raise ArithmeticError("could not resolve the slowest cooling mode")
    # Retain just the first, mean and last temperature per massive lead.
    observe = np.vstack([modes[:cells].mean(axis=0), weights@modes[:cells], modes[cells:cells+len(bead)]])
    for segment in spans.values():
        w = modes[segment]
        observe = np.vstack([observe,w[0],w.mean(axis=0),w[-1]])
    state = np.zeros_like(rate)
    values = [observe@state]
    means = []
    for index,(dt, watts) in enumerate(zip(steps, power)):
        z = -rate*dt
        impulse = modes[0]*watts*dt
        if drives is not None:
            impulse += (drives[:,index]@modes[cells:cells+len(bead)])*dt
        phi = np.expm1(z)/z
        means.append(observe@(phi*state + .5*hyp1f1(1, 3, z)*impulse))
        state = np.exp(z)*state + phi*impulse
        values.append(observe@state)
    count = len(bead)
    rod, skin, sensor = np.split(np.asarray(values).T, [1, 1+count])
    mean, surface, reading = np.split(np.asarray(means).T, [1, 1+count])
    sensor,tail = sensor[:count],sensor[count:]
    reading,avg = reading[:count],reading[count:]
    heat = contact[:, None]*(surface-reading)*steps
    wire = lead[:, None]*reading*steps
    detail = [{} for _ in wires]
    for j,(mass,side,n) in enumerate(wires):
        if mass:
            first,mean_wire,last = avg[:3]
            storage = mass*np.diff(tail[1])
            inlet = 2*n*lead[j]*(reading[j]-first)*steps
            tip = 2*n*lead[j]*last*steps
            loss = side*mean_wire*steps
            detail[j]["lead_mean_K"] = tail[1].tolist()
            avg,tail = avg[3:],tail[3:]
        elif side:
            z = np.sqrt(side/lead[j])
            storage = np.zeros_like(steps)
            inlet = wire[j]*z/np.tanh(z)
            tip = wire[j]*(2*z*np.exp(-z)/(-np.expm1(-2*z)))
            loss = wire[j]*z*np.tanh(z/2)
        else:
            continue
        wire[j] = inlet
        detail[j].update(lead_storage_J=storage.tolist(),lead_tip_J=tip.tolist(),
                         lead_side_J=loss.tolist(),
                         lead_residual_J=(inlet-storage-tip-loss).tolist())
    if drives is not None:
        for j,row in enumerate(drives):
            detail[j]["drive_J"] = (row*steps).tolist()
    lateral = h*L*mean[0]*steps
    stored = c*L*np.diff(rod[0])
    return dict(times_s=times.tolist(), rod_mean_K=rod[0].tolist(),
                rod_storage_J=stored.tolist(), side_J=lateral.tolist(),
                rod_residual_J=(power*steps-heat.sum(axis=0)-lateral-stored).tolist(),
                probes=[dict(surface_K=skin[j].tolist(), bead_K=sensor[j].tolist(),
                             exposure_K=reading[j].tolist(), contact_J=heat[j].tolist(),
                             lead_J=wire[j].tolist(), **detail[j],
                             residual_J=(heat[j]-wire[j]-bead[j]*np.diff(sensor[j])
                                         +detail[j].get("drive_J",0.)).tolist())
                        for j in range(count)])
