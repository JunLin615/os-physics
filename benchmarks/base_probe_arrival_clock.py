"""Continuous gate error ranges up to first lateral scattering on the seventh pulse."""
import argparse
import json
from math import hypot, isfinite, sqrt

import numpy as np
from scipy.linalg import eigh

from .base_probe_arrival import ACC, EDGES, TAU, TICKS
from .base_probe_arrival_mass import system

ARRIVAL = .2/sqrt(1920.)
SIDE = hypot(.2, .027)/sqrt(1920.)
JERK = 3250.  # x acceleration slope in m/s³ on the first ramp


def reflection(t):
    """Integrated lag of twice the retarded x base translation at the free end."""
    if not np.all((0 <= t) & (t < SIDE)):
        raise ValueError("requires times before lateral scattering")
    h = np.maximum(t-ARRIVAL, 0.)
    return 2*JERK*(h**4/24-TAU*h**3/6+TAU**2*h**2/2-TAU**3*h-TAU**4*np.expm1(-h/TAU))


def primitive(t, omega, coefficients):
    """Integral of indicated modal displacement plus indicated base translation."""
    out = np.zeros((len(t), 2))
    knots = np.array(TICKS)/10000
    slope = np.diff(ACC, axis=1)/10/np.diff(knots)
    jumps = np.diff(slope, axis=1, prepend=0.)
    for start, jump in zip(knots[:-1], jumps.T, strict=True):
        h = np.maximum(t-start, 0.)
        decay = np.exp(-h/TAU)
        base = h**4/24-TAU*h**3/6+TAU**2*h**2/2-TAU**3*h+TAU**4*(1-decay)
        phase = np.outer(h, omega)
        cosine = (np.cos(phase)+omega*TAU*np.sin(phase)-decay[:, None])/(1+(omega*TAU)**2)
        ramp = h*h/2-TAU*h+TAU**2*(1-decay)
        integral = (ramp[:, None]-((1-decay)[:, None]-cosine)/omega**2)/omega**2
        out += np.outer(base, jump)+integral @ (coefficients @ jump).T
    return out


def enclosure(a, b, ia, ib, speed):
    """Linear interpolation in each endpoint, then divide by the positive width."""
    width = b[:, None]-a[None, :]
    means = (ib[:, None, :]-ia[None, :, :])/width[:, :, None]
    norms = np.linalg.norm(means, axis=2)
    best = np.unravel_index(norms.argmax(), norms.shape)
    # Bilinear interpolation of area divided by duration is a convex
    # combination of corner means. Use component boxes for a norm floor.
    low, high = means.min(axis=(0, 1)), means.max(axis=(0, 1))
    floor = np.linalg.norm(np.maximum(0., np.maximum(low, -high)))
    radius = speed*(np.max(np.diff(a))**2+np.max(np.diff(b))**2)/(8*width.min())
    opening = 0 if a[0] == 0 else len(a)//2
    closing = len(b)//2
    return dict(lower_m=max(0., float(floor-radius)), upper_m=float(norms.max()+radius),
                interpolation_m=float(radius), sampled_max_m=float(norms.max()),
                maximizing_sample_s=[float(a[best[1]]), float(b[best[0]])],
                nominal_m=means[closing, opening].tolist())


def study(n=12, edge_us=50., cells=128, front=False, post=False):
    if not isfinite(edge_us) or not 0 <= edge_us < 150 or type(cells) is not int or cells < 1 or cells % 2:
        raise ValueError("need 0 <= edge error < 150 us and a positive even cell count")
    e = edge_us/1e6
    edges = np.array(EDGES)/10000
    if post:
        if not front or edge_us >= 15:
            raise ValueError("post gate needs --front and edge error below 15 us")
        edges = np.array([.00457, .0046])
    limit = SIDE if front else ARRIVAL
    grids = [np.linspace(max(0., x-e), x+e, cells+1) for x in edges]
    _, k, m, diagonal, read, force, _ = system(n)
    sizes = np.abs(ACC)/10
    impulse = (sizes[:, 1:]+sizes[:, :-1]) @ np.diff(TICKS)/20000
    rows = []
    for blend in (0., .5, 1.):
        square, modes = eigh(k, (1-blend)*m+blend*np.diag(diagonal))
        coeff = (read @ modes)[:, :, None]*(modes.T @ force)
        speed = np.linalg.norm(impulse+np.abs(coeff).sum(axis=1) @ impulse)
        areas = [primitive(x, np.sqrt(square), coeff) if x[-1] < limit else None for x in grids]
        if front:
            # The initial x ramp gives twice the retarded base velocity.
            speed += JERK*(SIDE-ARRIVAL)**2
            for x, area in zip(grids, areas, strict=True):
                if area is not None:
                    area[:, 0] -= reflection(x)
        windows = []
        for i, b in enumerate(grids[1:]):
            if areas[i+1] is None:
                windows.append(dict(unresolved="clock range reaches lateral scattering" if front
                                    else "clock range reaches the wavefront"))
            else:
                windows.append(enclosure(grids[i], b, areas[i], areas[i+1], speed))
        rows.append(dict(lumped_fraction=blend, speed_bound_m_s=float(speed), windows=windows))
    return dict(cells_per_edge=cells, axial=n, edge_us=edge_us,
                edges_s=edges.tolist(), front=front, arrival_s=ARRIVAL, side_s=SIDE,
                last_margin_us=(limit-edges[-1])*1e6, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edge-us", type=float, default=50.)
    parser.add_argument("--cells", type=int, default=128)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--front", action="store_true", help="include the first reflection")
    parser.add_argument("--post", action="store_true", help="use the 4.57–4.60 ms gate")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
