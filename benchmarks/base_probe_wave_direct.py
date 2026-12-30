"""Post hoc eighth pulse in physical coordinates, with a time truncation bound."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from os_physics.mesh import solve as mesh
from os_physics.solid_modes import _sparse_system
from .base_probe_wave_drag import ACCEL, DRAG, EDGES, INITIAL, SIZE, TAU, TIMES, request
from .base_probe_wave_locus import tip


def direct(n=12, k=2, order=20, step_us=25., edges=EDGES, *, slope_bounds=None, mirror="", observe=None):
    """All tip nodes, three lag states per node. Bound assumes exact arithmetic."""
    edges = np.asarray(edges, float)
    if (edges.ndim != 1 or len(edges) < 2 or not np.all(np.diff(edges) > 0)
            or edges[0] < 0 or edges[-1] > TIMES[-1]):
        raise ValueError("increasing gates inside forcing history required")
    if type(order) is not int or order < 2 or not 0 < step_us < np.inf:
        raise ValueError("order >= 2 and positive maximum step required")
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    structure = request(n, k)["structure"]
    structure["tetrahedra"] = grid["tetrahedra"]
    free, K, M, full, _ = _sparse_system(**structure)
    nodes = np.array(grid["node_sets"]["x+"])
    dofs = np.searchsorted(free, 3*nodes[:, None]+np.arange(3))
    solve = splu(M.tocsc()).solve
    loads = -solve(full[free] @ np.tile(np.eye(3), (full.shape[0]//3, 1)))
    selectors = np.zeros((len(free), dofs.size))
    selectors[dofs.ravel(), np.arange(dofs.size)] = 1.
    dual = splu(K.tocsc()).solve(selectors)
    compliance = np.sqrt(dual[dofs.ravel(), np.arange(dofs.size)]).reshape(dofs.shape)
    u, v = np.zeros((2, len(free)))
    sensor = np.broadcast_to(INITIAL, dofs.shape)
    energy = 0.
    lag_bound = np.zeros_like(sensor)
    areas = np.zeros((len(edges)-1, *dofs.shape))
    slopes = np.zeros_like(areas)
    knots = np.union1d(TIMES[TIMES < edges[-1]], edges)
    steps = 0
    for left, right in zip(knots[:-1], knots[1:], strict=True):
        gate = np.searchsorted(edges, left, side="right")-1
        count = int(np.ceil((right-left)*1e6/step_us))
        h = (right-left)/count
        a, b = np.array([np.interp([left, right], TIMES, x) for x in ACCEL]).T
        change = loads @ ((b-a)/count)
        force = loads @ a
        for index in range(count):
            steps += 1
            du, dv, ds = u, v, sensor
            if observe is not None:
                terms = [(du, dv, ds)]
            integral = sensor
            slope = np.zeros_like(sensor)
            for j in range(1, order+2):
                accel = -solve(K @ du)-DRAG*dv
                if j == 1:
                    accel += force+index*change
                elif j == 2:
                    accel += change
                du, dv, ds = (h/j*dv, h/j*accel, h/j*(du[dofs]-ds)/TAU)
                if j <= order:
                    if observe is not None:
                        terms.append((du, dv, ds))
                    u, v, sensor = u+du, v+dv, sensor+ds
                    integral = integral+ds/(j+1)
                    if slope_bounds is not None:
                        slope += j*abs(ds)/h
            if observe is not None:
                observe(left, right, count, index, gate, terms)
            # The discarded coefficient equals the integrated defect up
            # to sign. The mechanical semigroup contracts in energy norm.
            energy += np.sqrt(du @ (K @ du) + dv @ (M @ dv))
            lag_bound += abs(ds)
            if gate >= 0:
                areas[gate] += h*integral
                slopes[gate] = np.maximum(slopes[gate], slope)
    readings = areas/np.diff(edges)[:, None, None]
    bounds = compliance*energy+lag_bound
    if not np.isfinite(readings).all() or not np.isfinite(bounds).all():
        raise ArithmeticError("nonfinite recurrence, shorten the step")
    if slope_bounds is not None:
        # Add the state error in (u-sensor)/tau to the polynomial bound.
        slope_bounds.extend(slopes+(compliance*energy+bounds)/TAU)
    return readings.transpose(1, 0, 2), bounds, steps


def study(n=12, k=2, order=20, step_us=25.):
    readings, bounds, steps = direct(n, k, order, step_us)
    _, _, modal = tip(n, k, "")
    diff = readings-modal
    return dict(cells=[n, k, k], order=order, step_us=step_us, steps=steps,
                truncation_max_m=float(np.linalg.norm(bounds, axis=-1).max()),
                modal_difference_max_m=float(np.linalg.norm(diff, axis=-1).max()),
                difference_by_gate_m=np.max(abs(diff), axis=0).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--order", type=int, default=20)
    parser.add_argument("--step-us", type=float, default=25.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
