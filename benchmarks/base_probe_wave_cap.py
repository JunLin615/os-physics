"""Finite peak sensitivity and shared delay on the used eighth synthetic pulse."""
import argparse
from fractions import Fraction
import json

import numpy as np
from scipy.optimize import linprog

from os_physics.base_probe_cap import _partition, _repair, _support
from .base_probe_wave_offset import regions, traces


def triangulate(pieces):
    areas, triangles, fields, coords = [], [], [], []
    index = 0
    for points, field in pieces:
        fields.append(field)
        coords.extend(points)
        for j in range(2, len(points)):
            a, b = points[j-1]-points[0], points[j]-points[0]
            area = abs(a[0]*b[1]-a[1]*b[0])/2
            if area:
                triangles.append([index, index+j-1, index+j])
                areas.append(Fraction(area))
        index += len(points)
    total = sum(areas)
    if not np.isclose(float(total), .048*.008, rtol=1.e-12, atol=0.):
        raise ArithmeticError("incomplete observation region")
    return np.asarray(coords), np.concatenate(fields, axis=1), np.asarray(triangles), [a/total for a in areas]


def trial(values, areas, cap, iterations):
    return _trial(values, areas, cap, iterations, None, None)[:4]


def _center(mass, coordinates):
    return [sum(w*Fraction(x) for w, x in zip(mass, axis, strict=True)) for axis in coordinates.T]


def _trial(values, areas, cap, iterations, coordinates, radius):
    """Minimize maximum Euclidean gate norm with an optional centroid disk."""
    count = len(areas)
    limits = [min(Fraction(1), cap*a) for a in areas]
    mass = areas
    best = np.inf
    cuts, planes = [], []
    dual = np.zeros(values.shape[1:])
    position = np.zeros(2)
    if radius is not None:
        nominal = np.linalg.norm(np.asarray(areas, float) @ coordinates)
        if nominal >= radius or sum(x*x for x in _center(areas, coordinates)) >= Fraction(radius)**2:
            raise ArithmeticError("uniform centroid unresolved")
    for _ in range(iterations):
        weights = np.asarray(mass, float)
        errors = np.einsum("i,ijk->jk", weights, values)
        norms = np.linalg.norm(errors, axis=-1)
        j = norms.argmax()
        candidate = mass
        if radius is not None:
            center = weights @ coordinates
            size = np.linalg.norm(center)
            if size:
                planes.append(center/size)
            # Leave a small interior margin on the primal witness only.
            target = radius*(1-1.e-12)
            if size > target:
                # Convexity preserves the cap when mixing toward uniform.
                alpha = Fraction(max(0., (target-nominal)/(size-nominal))) if size > nominal else 0
                candidate = [a+alpha*(w-a) for a, w in zip(areas, mass, strict=True)]
                if np.linalg.norm(np.asarray(candidate, float) @ coordinates) > radius:
                    candidate = areas
        actual = np.einsum("i,ijk->jk", np.asarray(candidate, float), values)
        peak = np.linalg.norm(actual, axis=-1).max()
        if peak < best and (radius is None or
                            sum(x*x for x in _center(candidate, coordinates)) <= Fraction(radius)**2):
            best, witness, vector = peak, candidate, actual
        if best == 0:
            break
        direction = np.zeros_like(errors)
        if norms[j]:
            direction[j] = errors[j]/norms[j]
        cuts.append(direction)
        rows = np.einsum("dgi,sgi->ds", cuts, values)
        matrix = np.column_stack((rows, -np.ones(len(rows))))
        rhs = np.zeros(len(rows))
        if planes:
            matrix = np.vstack((matrix, np.column_stack((planes @ coordinates.T, np.zeros(len(planes))))))
            rhs = np.r_[rhs, np.full(len(planes), radius)]
        fit = linprog(np.r_[np.zeros(count), 1.], matrix, rhs,
                      np.r_[np.ones(count), 0.][None], [1.],
                      bounds=[(0., float(x)) for x in limits]+[(None, None)], method="highs")
        if not fit.success:
            break
        multipliers = -fit.ineqlin.marginals
        proposal = np.einsum("d,dgi->gi", multipliers[:len(cuts)], cuts)
        factor = max(1., np.linalg.norm(proposal, axis=-1).sum())
        dual = proposal/factor
        if planes:
            position = multipliers[len(cuts):] @ planes/factor
        mass = _repair(fit.x[:-1], limits)
        if best-fit.fun < 1.e-5:
            break
    return best, witness, vector, dual, position


def study(n=26, cells=8, subdivisions=4, caps=(1., 2., 5., 10.), iterations=20, centroid_mm=None):
    if (not all(type(x) is int and x >= 1 for x in (n, cells, subdivisions, iterations))
            or not caps or not all(1 <= x < np.inf for x in caps)):
        raise ValueError("positive integer counts and caps at least one required")
    from .base_probe_wave_drag import POINT

    if centroid_mm is not None and not 0 < centroid_mm < np.inf:
        raise ValueError("positive finite centroid radius in mm required")
    shifts = np.linspace(0., 20.e-6, cells+1)
    values, margins, tail = traces(n, 2, shifts)
    points, field, indices, areas = triangulate(regions(n, 2, 24., 4., values))
    template = _partition(subdivisions).mean(1)/subdivisions
    coord = (template @ points[indices]).reshape(-1, 2)
    sub = np.einsum("si,vtigk->vtsgk", template, field[:, indices]).reshape(len(shifts), -1, 6, 3)
    pieces = [a/len(template) for a in areas for _ in template]
    results = []
    for cap in caps:
        offsets = (coord-POINT[1:])*1.e3
        trials = [_trial(row, pieces, Fraction(cap), iterations, offsets, centroid_mm) for row in sub]
        best = min(range(len(shifts)), key=lambda k: trials[k][0])
        upper, weights, vector, _, _ = trials[best]
        floors = []
        for i, margin in enumerate(margins):
            floor = 0.
            for *_, direction, position in trials[i:i+2]:
                ends = np.einsum("vngi,gi->vn", field[i:i+2], direction)
                if centroid_mm is not None:
                    ends += ((points-POINT[1:])*1.e3 @ position
                             - centroid_mm*np.linalg.norm(position))
                floor = max(floor, min(_support(row, indices, areas, cap) for row in ends))
            floors.append(floor-margin-tail)
        if min(floors) > upper+tail:
            raise ArithmeticError("inconsistent cap interval")
        results.append(dict(cap=cap, minimum_peak_nm=[max(0., float(min(floors))), float(upper+tail)],
                            delay_us=float(shifts[best]*1.e6), errors_nm=vector.tolist(),
                            centroid_offset_mm=[str(x) for x in _center(weights, offsets)],
                            centroid_m=(np.asarray(weights, float) @ coord).tolist(),
                            masses=[str(x) for x in weights]))
    return dict(n=n, cells=cells, subdivisions=subdivisions, centroid_mm=centroid_mm, chord_nm=float(max(margins)),
                modal_and_time_nm=float(tail), results=results)


def replay(result, cap):
    """Re-evaluate one finite area trial through native all-mode centroid probes."""
    from os_physics.project import run
    from .base_probe_wave_drag import EDGES, POINT, green, request

    choice, = [r for r in result["results"] if r["cap"] == cap]
    n, divisions = result["n"], result["subdivisions"]
    points, _, indices, areas = triangulate(
        regions(n, 2, 24., 4., np.zeros((9, 1, 1, 1))))
    template = _partition(divisions).mean(1)/divisions
    centers = (template @ points[indices]).reshape(-1, 2)
    weights = list(map(Fraction, choice["masses"]))
    limits = [Fraction(cap)*a/len(template) for a in areas for _ in template]
    if sum(weights) != 1 or any(not 0 <= w <= b for w, b in zip(weights, limits, strict=True)):
        raise ValueError("invalid normalized trial density")
    if result.get("centroid_mm") is not None:
        center = _center(weights, (centers-POINT[1:])*1.e3)
        if sum(x*x for x in center) > Fraction(result["centroid_mm"])**2:
            raise ValueError("trial centroid outside specified disk")
    data = request(n)
    edges = EDGES+choice["delay_us"]*1.e-6
    active = [i for i, w in enumerate(weights) if w]
    data["relative_probes"] = {
        f"{axis}{i}": dict(spec, point_m=[POINT[0], *centers[i]],
                            windows_s=np.column_stack((edges[:-1], edges[1:])).tolist())
        for axis, spec in data["relative_probes"].items() for i in active}
    result = run(data, "base_history")["relative_probes"]
    means = np.zeros((6, 3))
    for d, axis in enumerate("xyz"):
        for i in active:
            point, = result[f"{axis}{i}"]["candidates"]
            means[:, d] += float(weights[i])*np.asarray(point["predicted_m"])
    errors = (means-green(48))*1.e9
    return dict(active=len(active), peak_nm=float(np.linalg.norm(errors, axis=1).max()),
                max_change_nm=float(abs(errors-choice["errors_nm"]).max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=26)
    parser.add_argument("--cells", type=int, default=8)
    parser.add_argument("--subdivisions", type=int, default=4)
    parser.add_argument("--caps", type=float, nargs="+", default=[1., 2., 5., 10.])
    parser.add_argument("--centroid-mm", type=float)
    parser.add_argument("--replay", type=float)
    args = vars(parser.parse_args())
    cap = args.pop("replay")
    result = study(**args)
    if cap is not None:
        result["replay"] = replay(result, cap)
    print(json.dumps(result, allow_nan=False))
