"""Transfer eight P1 temperatures and retry the warm step on nested meshes."""
import json

import numpy as np
from scipy.optimize import root

from .shoe_face import study, equations
from .shoe_face_rates import integrate
from .shoe_folds import geometry
from .shoe_ode import moments
from .shoe_tree import FAILURES


def prolong(initial_K, divisions):
    """Interpolate the coarse tetrahedra, preserving their common diagonal."""
    values = np.asarray(initial_K, float)
    if values.shape != (8,) or not np.all(np.isfinite(values) & (values > 0)):
        raise ValueError("eight positive temperatures required")
    points = np.asarray(geometry(divisions)["nodes_m"])/[.02, .01, .01]
    # From vertex 000 to 111, switch axes in decreasing coordinate order.
    axes = np.argsort(-points, axis=1)
    path = np.cumsum(1 << axes, axis=1)
    coords = np.take_along_axis(points, axes, axis=1)
    weights = -np.diff(coords, axis=1, prepend=1., append=0.)
    return np.sum(weights*np.column_stack((np.full(len(path), values[0]), values[path])), axis=1)


def hot_area(rise, divisions):
    """Geometric area of the shoe face above 320 K, irrespective of contact."""
    faces = geometry(divisions)["faces"]["x+"]
    excess = np.asarray(rise)-20
    return 5e-5/divisions**2 * sum(moments(excess[ids])[0].sum() for ids in faces)


def compare(initial_K, divisions=2, rtol=1e-7):
    rise = prolong(initial_K, divisions)-300
    step = equations(divisions=divisions)

    def inspect(state):
        residual, _, area = step(state, 2.5)
        return dict(temperature_K=(300+state).tolist(), above_bath_K=max(0., max(state)-20.),
                    above_bath_m2=hot_area(state, divisions),
                    area_m2=area, max_residual_J=max(abs(residual)))

    def follow(row):
        try:
            row["holds"] = integrate(row["temperature_K"], rtol, divisions=divisions)
        except FAILURES as exc:
            row["unresolved"] = str(exc)

    transferred = inspect(rise)
    follow(transferred)
    retry = {}
    try:
        result = root(lambda t: step(t, 2.5)[0], rise, tol=1e-11)
        retry.update(inspect(result.x))
        if not result.success or not retry["max_residual_J"] < 1e-9:
            raise RuntimeError(result.message if not result.success else "large residual")
        follow(retry)
    except FAILURES as exc:
        retry["unresolved"] = str(exc)
    return dict(divisions=divisions, rtol=rtol, transferred=transferred, retry=retry)


if __name__ == "__main__":
    for trial in study()["trials"]:
        for n in (1, 2, 3):
            row = dict(initial=trial, divisions=n)
            if "end_K" in trial:
                try:
                    row.update(compare(trial["end_K"], n))
                except FAILURES as exc:
                    row["unresolved"] = str(exc)
            print(json.dumps(row, allow_nan=False), flush=True)
