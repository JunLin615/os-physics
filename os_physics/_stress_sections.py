"""Integrate one-sided P1/P2 stress over an undeformed coordinate rectangle."""
from fractions import Fraction as Q
from math import factorial, fsum

import numpy as np

from ._material_stress import _bary, _evaluate


def _clip(poly, nodes):
    # Preserve positions and any previously attached shape functions.
    poly = [p + _bary(nodes, p[:3]) for p in poly]
    for k in range(-4, 0):
        out = []
        for a, b in zip(poly[-1:]+poly[:-1], poly):
            if a[k]*b[k] < 0:
                t = a[k]/(a[k]-b[k])
                out.append(tuple(x+t*(y-x) for x, y in zip(a, b)))
            if b[k] >= 0:
                out.append(b)
        poly = out
    return poly


def _weights(vertices, taper):
    """Integrate the taper times each triangle basis, divided by triangle area."""
    if taper is None:
        return [Q(1, 3)]*3
    # Multiply four linear factors in triangle barycentric coordinates.
    poly = {(0, 0, 0): Q(1)}
    for axis, start, end in taper:
        values = [(v[axis]-end)/(start-end) for v in vertices]
        for _ in range(2):
            nxt = {}
            for powers, coeff in poly.items():
                for k, value in enumerate(values):
                    if value:
                        p = list(powers)
                        p[k] += 1
                        key = tuple(p)
                        nxt[key] = nxt.get(key, Q())+value*coeff
            poly = nxt
    result = [Q()]*3
    for (a, b, c), value in poly.items():
        moment = value*2*factorial(a)*factorial(b)*factorial(c)/factorial(7)
        for k, power in enumerate((a, b, c)):
            result[k] += (power+1)*moment
    return result


def _mean(poly, i, j, taper=None):
    """Area and affine averages via a fan anchored at the first vertex."""
    area = Q(0)
    moments = [Q(0)]*8
    for b, c in zip(poly[1:], poly[2:]):
        a = poly[0]
        w = abs((b[i]-a[i])*(c[j]-a[j])-(b[j]-a[j])*(c[i]-a[i]))/2
        if not w:
            continue
        weights = _weights((a, b, c), taper)
        area += w*sum(weights)
        for k in range(8):
            moments[k] += w*sum(x*v[k+3] for x, v in zip(weights, (a, b, c)))
    return area, [v/area for v in moments] if area else []


def _candidates(grid, lo, hi, axis, side):
    for index, ids in enumerate(grid["tetrahedra"]):
        nodes = [grid["nodes_m"][i] for i in ids]
        bounds = [(min(v), max(v)) for v in zip(*nodes)]
        if any(b < l or a > h for (a, b), l, h in zip(bounds, lo, hi)):
            continue
        # A coplanar face belongs only to the requested half-space.
        if bounds[axis][int(side == "+")] != lo[axis]:
            yield index, ids, nodes


def sections(source, target, rise, options, fields, specs):
    if not isinstance(specs, dict) or not specs:
        raise ValueError("expected named stress sections")
    u = np.asarray(fields["displacement_m"])
    mids = {tuple(edge): v for edge, v in
            zip(fields.get("mid_edges", []), fields.get("mid_displacement_m", []), strict=True)}
    result = {}
    for name, spec in specs.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(spec, dict)
                or set(spec)-{"taper_peak_m"} != {"frame", "lower_m", "upper_m", "side"}
                or spec["frame"] != target["frame"] or spec["side"] not in ("-", "+")):
            raise ValueError("need target frame, lower_m, upper_m and section side - or +")
        bounds = [spec["lower_m"], spec["upper_m"]]
        if any(not isinstance(v, (list, tuple)) or len(v) != 3
               or any(type(z) not in (float, int) or not np.isfinite(float(z)) for z in v)
               for v in bounds):
            raise ValueError("expected finite section corners")
        lo, hi = [tuple(map(Q, v)) for v in bounds]
        lengths = [b-a for a, b in zip(lo, hi)]
        if min(lengths) < 0 or lengths.count(0) != 1:
            raise ValueError("section needs one fixed coordinate and two positive lengths")
        axis = lengths.index(0)
        i, j = (axis+1)%3, (axis+2)%3
        area = lengths[i]*lengths[j]
        if not 0 < float(area) < np.inf:
            raise ValueError("unrepresentable section area")
        taper = None
        effective = area
        if "taper_peak_m" in spec:
            peak = spec["taper_peak_m"]
            if (not isinstance(peak, (list, tuple)) or len(peak) != 3 or
                    any(type(x) not in (int, float) or x not in (l, h)
                        for x, l, h in zip(peak, lo, hi))):
                raise ValueError("taper_peak_m must be a section corner")
            taper = [(k, Q(peak[k]), lo[k]+hi[k]-Q(peak[k])) for k in (i, j)]
            effective /= 9
            if not float(effective):
                raise ValueError("unrepresentable effective area")
        rect = [lo, tuple(hi[k] if k == i else lo[k] for k in range(3)), hi,
                tuple(hi[k] if k == j else lo[k] for k in range(3))]
        args = lo, hi, axis, spec["side"]
        thermal = list(_candidates(source, *args))
        covered = Q(0)
        terms = []
        for cell, ids, nodes in _candidates(target, *args):
            poly = _clip(rect, nodes)
            if len(poly) < 3:
                continue
            for _, src, vertices in thermal:
                weight, shape = _mean(_clip(poly, vertices), i, j, taper)
                if not weight:
                    continue
                covered += weight
                temp = sum(w*Q(t) for w, t in zip(shape[4:], rise[src].tolist()))
                stress = _evaluate(np.asarray(nodes), ids, options, cell, u, mids,
                                   shape[:4], float(temp))[0]
                terms.append(float(weight/effective)*stress)
        if covered != effective:
            raise ValueError(f"{name}: incomplete or repeated section coverage on requested side")
        mean = np.array([fsum(row) for row in zip(*terms)])
        indices = ((0, 3, 5), (3, 1, 4), (5, 4, 2))[axis]
        force = mean[list(indices)]*float(effective)
        if not np.isfinite(mean).all() or not np.isfinite(force).all():
            raise ArithmeticError("nonfinite section stress or force")
        result[name] = dict(spec, axis="xyz"[axis], area_m2=float(area), pieces=len(terms),
                            mean_stress_Pa=mean.tolist(), positive_normal_force_N=force.tolist())
        if taper:
            result[name]["effective_area_m2"] = float(effective)
    return result
