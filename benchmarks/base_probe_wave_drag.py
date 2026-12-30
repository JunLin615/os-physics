"""Eighth registered synthetic observation, mass damping after the normal front."""
import argparse
import json
from math import hypot, pi, sqrt

import numpy as np
from scipy.special import i0, roots_legendre

from os_physics.mesh import solve as mesh
from os_physics.project import run
from .base_probe_wave import LIMIT

SIZE = (.12, .24, .18)
POINT = (.12, .103, .081)
SPEED = (sqrt(1920), sqrt(640), sqrt(640))
DRAG = 280.
TIMES = np.array([0, 450, 950, 1850, 2550, 3050, 3500])*1e-6
EDGES = np.array([0, 1600, 2650, 2800, 2950, 3100, 3250])*1e-6
ACCEL = np.array([[0, 1.6, -.5, .9, -.8, .2, 0],
                  [0, .7, -1.3, .2, .8, -.6, 0],
                  [0, -1.1, .8, -.3, -.7, 1.2, 0]])
TAU = np.array([110, 260, 75])*1e-6
INITIAL = np.array([31., -48., 27.])*1e-9
CONTROL = 1e-16


def request(n=12, k=2):
    grid = mesh([n, k, k], list(SIZE), "bench")
    structure = dict(frame="bench", nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                     fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)],
                     materials=[dict(E_Pa=1920000., nu=.25, rho_kg_m3=1200.)],
                     material_ids=[0]*len(grid["tetrahedra"]))
    probes = {}
    for i, axis in enumerate("xyz"):
        probes[axis] = dict(frame="bench", point_m=list(POINT), axis=np.eye(3)[i].tolist(),
                            tolerance_m=1e-10, windows_s=np.column_stack((EDGES[:-1], EDGES[1:])).tolist(),
                            readout=dict(tau_s=float(TAU[i]), initial_m=float(INITIAL[i])))
    return dict(source="Synthetic eighth mass-damped pulse", structure=structure,
                mass_per_s=DRAG, stiffness_s=0., times_s=TIMES.tolist(),
                base_m_s2=ACCEL.T.tolist(), relative_probes=probes)


def green(order, drag=DRAG):
    """Odd root, even tip. Integrate the signed velocity impulse and sensor aperture."""
    beta = drag/2
    q, w = roots_legendre(order)
    q, w = (q+1)/2, w/2
    outputs = []
    for i, speed in enumerate(SPEED):
        delay = SIZE[0]/speed
        if EDGES[-1] >= 3*delay:
            raise ValueError("requires at most one front")
        tau = TAU[i]
        areas = INITIAL[i]*tau*(-np.expm1(-EDGES/tau))
        jumps = np.diff(np.diff(ACCEL[i])/np.diff(TIMES), prepend=0.)
        for j, end in enumerate(EDGES):
            for start, jump in zip(TIMES[:-1], jumps, strict=True):
                h = end-start
                if h <= 0:
                    break
                for a, b in ((0., min(h, delay)), (delay, h)):
                    if b <= a:
                        continue
                    age = a+(b-a)*q
                    kernel = -np.expm1(-drag*age)/drag if drag else age.copy()
                    if a == delay:
                        x = delay+np.outer(age-delay, q)
                        inside = np.sqrt(np.maximum(0., age[:, None]**2-x*x))
                        kernel -= 2*np.exp(-beta*age)*(age-delay)*(i0(beta*inside) @ w)
                    s = h-age
                    lag_area = s**2/2-tau*s-tau**2*np.expm1(-s/tau)
                    areas[j] -= (b-a)*jump*(w @ (kernel*lag_area))
        outputs.append(np.diff(areas)/np.diff(EDGES))
    return np.array(outputs).T


def modes(count=8192, drag=DRAG):
    """Sum the damped remainder after exact static tip flexibility."""
    if type(count) is not int or count < 1 or not 0 <= drag < pi*min(SPEED)/SIZE[0]:
        raise ValueError("positive count and underdamped spectrum required")
    beta = drag/2
    j = np.arange(count)
    b = 2*(-1.)**j/(pi*(j+.5))
    outputs, tail = [], []
    for i, speed in enumerate(SPEED):
        unit = pi*speed/SIZE[0]
        omega = unit*(j+.5)
        nu = np.sqrt(omega**2-beta**2)
        pole = -beta+1j*nu
        offset = drag/omega**2
        scale = offset+1j*(1-beta*offset)/nu
        tau = TAU[i]
        decay = 1-np.exp(-EDGES/tau)
        areas = INITIAL[i]*tau*decay
        changes = np.diff(np.diff(ACCEL[i])/np.diff(TIMES), prepend=0.)
        for start, jump in zip(TIMES[:-1], changes, strict=True):
            t = np.maximum(EDGES-start, 0.)[:, None]
            memory = tau*(1-np.exp(-t/tau))
            static = (t*t/2-tau*(t-memory))[:, 0]*SIZE[0]**2/(2*speed**2)
            harmonic = (np.expm1(pole*t)/pole-memory)/(1+tau*pole)
            rest = (scale*harmonic).real-offset*(t-memory)
            areas -= jump*(static+rest @ (b/omega**2))
        outputs.append(np.diff(areas)/np.diff(EDGES))
        first = unit*(count+.5)
        factor = drag/first+1/sqrt(1-(beta/first)**2)
        tail.append(sum(abs(changes))*2*factor/(3*pi*(unit*count)**3))
    return np.array(outputs).T, np.array(tail)


def study(count=8192):
    first = SIZE[0]/SPEED[0]
    distance = min(min(x, width-x) for x, width in zip(POINT[1:], SIZE[1:], strict=True))
    side = hypot(SIZE[0], distance)/SPEED[0]
    low, reference = green(32), green(48)
    spectral, tail = modes(count)
    verified = bool(first < EDGES[-2] and EDGES[-1] < side
                    and np.max(abs(reference-low)) <= CONTROL
                    and np.max(abs(reference-spectral)) <= CONTROL and max(tail) <= CONTROL)
    rows = []
    for n, k in ((12, 2), (6, 2), (24, 2), (12, 4)):
        row = dict(cells=[n, k, k], within=None)
        rows.append(row)
        try:
            result = run(request(n, k), "base_history")
            if result["count"] != n*(k+1)**2*3:
                raise ArithmeticError("expected full modes")
            cols = []
            for axis in "xyz":
                probe, = result["relative_probes"][axis]["candidates"]
                cols.append(probe["predicted_m"])
            predicted = np.array(cols).T
            delta = predicted-reference
            error = np.linalg.norm(delta, axis=1)
            residual = abs(predicted-spectral)
            lower = np.linalg.norm(np.maximum(0., residual-tail), axis=1)
            upper = np.linalg.norm(residual+tail, axis=1)
            if not np.isfinite(error).all():
                raise ArithmeticError("nonfinite displacement")
            row.update(count=result["count"], minus_green_m=delta.tolist(), norms_m=error.tolist(),
                       spectral_lower_m=lower.tolist(), spectral_upper_m=upper.tolist())
            if verified:
                row["within"] = [True if max(a, c) <= LIMIT else False if min(a, b) > LIMIT
                                 else None for a, b, c in zip(error, lower, upper, strict=True)]
        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    primary = rows[0]["within"]
    return dict(terms=count, first_s=first, side_s=side, edges_s=EDGES.tolist(), limit_m=LIMIT,
                green_m=reference.tolist(), green_change_m=(reference-low).tolist(),
                modes_minus_green_m=(spectral-reference).tolist(), tail_m=tail.tolist(),
                reference_checked=verified, rows=rows,
                primary_within=None if primary is None or None in primary else all(primary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--modes", type=int, default=8192)
    args = parser.parse_args()
    print(json.dumps(request() if args.emit else study(args.modes), allow_nan=False))
