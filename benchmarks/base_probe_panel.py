"""Cover arbitrary static nonnegative response on a synthetic P1 sensor panel."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.base_probe_patch import clip, cross
from os_physics.modal_aperture import capped_minimum
from os_physics.modal_gate_box import clock_averages
from os_physics.modal_pencil import tail_error
from os_physics.solid_modes import _system
from .base_probe_gap import upward
from .base_probe_gate_holdout import COUNT, request
from .base_probe_pencil import ideal


def panel(structure, dy, dz):
    """Exact clipped vertices and a uniform mean. Coordinates in mm."""
    dy, dz = Q(dy), Q(dz)
    y, z = Q(73), Q(56)
    rect = [(y-dy,z-dz), (y+dy,z-dz), (y+dy,z+dz), (y-dy,z+dz)]
    if min(dy, dz) <= 0:
        raise ValueError("positive half widths required")
    xyz = np.rint(np.asarray(structure["nodes_m"])*300).astype(int)
    nodes = {i: (Q(int(b)*10, 3), Q(int(c)*10, 3))
             for i, (a, b, c) in enumerate(xyz) if a == 60}
    vertices = {}
    pieces = []
    area = Q()
    mean = np.full(len(xyz), Q(), object)
    for cell in structure["tetrahedra"]:
        face = [i for i in cell if i in nodes]
        if len(face) != 3:
            continue
        face = sorted(face)
        if cross(*(nodes[i] for i in face)) < 0:
            face.reverse()
        tri = [nodes[i] for i in face]
        poly = clip(tri, rect)
        for p in poly:
            row = np.full(len(xyz), Q(), object)
            row[face] = [cross(tri[i-2], tri[i-1], p)/cross(*tri) for i in range(3)]
            if p in vertices and not np.array_equal(vertices[p], row):
                raise ArithmeticError("discontinuous interface")
            vertices[p] = row
        for j in range(2, len(poly)):
            a, b, c = poly[0], poly[j-1], poly[j]
            measure = cross(a, b, c)/2
            if measure > 0:
                pieces.append((measure/(4*dy*dz), (a, b, c)))
            area += measure
            mean += measure*(vertices[a]+vertices[b]+vertices[c])/3
    if area != 4*dy*dz:
        raise ValueError("panel outside the synthetic end face")
    return vertices, mean/area, pieces


def cap_threshold(points, pieces, local, steps=14):
    """Bracket the onset of possible sign reversal of gate 3 minus 2."""
    areas = [w for w, _ in pieces]
    field = dict(zip(points, local, strict=True))

    def minimum(j, ratio):
        values = [[field[p][-1][j] for p in tri] for _, tri in pieces]
        return capped_minimum(areas, values, ratio, steps=32)["minimum"]

    def bisect(j):
        a, b = Q(1), Q(2)
        if minimum(j, a)[0] <= 0 or minimum(j, b)[1] >= 0:
            return None
        for _ in range(steps):
            t = (a+b)/2
            lo, hi = minimum(j, t)
            if lo > 0:
                a = t
            elif hi < 0:
                b = t
            else:
                break
        return a, b

    positive, negative = bisect(0), bisect(1)
    if positive is None or negative is None:
        return dict(unresolved=True)
    a, b = positive[0], negative[1]
    ceilings = [[field[p][-1][1] for p in tri] for _, tri in pieces]
    trial = capped_minimum(areas, ceilings, b, steps=32)
    return dict(positive_through=float(a), negative_trial_at=float(b),
                upper_weight=str(trial["upper_weight"]),
                levels_m=list(map(str, trial["levels"])),
                triangles=[[points.index(p) for p in tri] for _, tri in pieces],
                guaranteed_floor_m=-upward(-minimum(0, a)[0]),
                trial_ceiling_m=upward(trial["minimum"][1]))


def problem(count, *, drive=(1, 1), mirror=""):
    data = request(True)
    if mirror:
        from .base_probe_mesh import case
        data["structure"] = case([5, 3, 2], mirror)["structure"]
    def scale(y, z):
        return [[a, b*y, c*z] for a, b, c in data["base_m_s2"]]

    data["base_m_s2"] = [scale(1, 0), scale(0, 1)] if drive is None else scale(*drive)
    probe = data["relative_probes"]["side"]
    free, k, m, mass, _ = _system(**data["structure"])
    square, modes = eigh(k, m)
    vectors = modes[:, count:]
    exact_k, exact_m = ideal(data["structure"])
    grid = np.ix_(free, free)
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    base = np.vectorize(lambda x: Q(str(x)), otypes=[object])(data["base_m_s2"])
    loads = -base @ (exact_m[free] @ rigid.astype(int).astype(object)).T
    force = -np.asarray(data["base_m_s2"]) @ (vectors.T @ (mass[free] @ rigid)).T
    decay = data["mass_per_s"]+data["stiffness_s"]*square[count:]
    sizes = [(1, Q(1, 5)), (4, 2)]
    rows, regions = [], []
    for dy, dz in sizes:
        vertices, mean, pieces = panel(data["structure"], dy, dz)
        regions.append((len(rows), list(vertices), pieces))
        rows.extend([mean, *vertices.values()])
    read = np.kron(np.array(rows), [0, Q(4, 5), Q(3, 5)])[:, free]
    projection = read.astype(float) @ vectors
    return (probe, sizes, rows, regions, exact_m[grid], exact_k[grid], square, modes,
            data["times_s"], loads, read, force, projection, decay)


def study(bits=160, total=False):
    count = 0 if total else COUNT
    (probe, sizes, rows, regions, m, k, square, modes, times,
     loads, read, force, projection, decay) = problem(count)
    reports = tail_error(m, k, square, modes, count, times, loads, read, force, projection,
                         decay, mass_per_s=20, stiffness_s=Q(1, 10000))
    contrasts = np.vstack((np.eye(5), [0, -1, 1, 0, 0]))
    boxes = clock_averages(square[count:], decay, projection, times, force,
                           probe["windows_s"], probe["readout"]["tau_s"], bits=bits,
                           offset_s=(0, Q(1, 50000)), rate=(Q(9999, 10000), Q(10001, 10000)),
                           contrasts=contrasts, initial=probe["readout"]["initial_m"] if total else 0)
    results = []
    for box, report in zip(boxes, reports, strict=True):
        error = report["readout_error_m"]
        results.append([[-upward(n*error-a), upward(b+n*error)]
                        for (a, b), n in zip(box, [1]*5+[2], strict=True)])
    out = []
    for (dy, dz), (start, points, pieces) in zip(sizes, regions, strict=True):
        local = results[start+1:start+1+len(points)]
        envelope = [[min(a for a, b in group), max(b for a, b in group)]
                    for group in zip(*local, strict=True)]
        halves = []
        if len(points) == 4 and np.count_nonzero(rows[start]) == 3:
            # This panel lies in one triangle. Its two half means are
            # 3/8 on each near corner and 1/8 on each far corner.
            for side in (-1, 1):
                weights = [Q(2+side*(y-73)/dy, 8) for y, z in points]
                bounds = [sum(w*Q(row[-1][j]) for w, row in zip(weights, local, strict=True))
                          for j in (0, 1)]
                halves.append([-upward(-bounds[0]), upward(bounds[1])])
        out.append(dict(half_width_mm=[float(dy), float(dz)], uniform_m=results[start],
                        cap=None if total else cap_threshold(points, pieces, local),
                        arbitrary_m=envelope, halves_third_minus_second_m=halves,
                        contrast_vertices=[dict(yz_mm=list(map(str, p)), third_minus_second_m=x[-1])
                                           for p, x in zip(points, local, strict=True)]))
    keys = ["readout_error_m"]
    if total:
        keys += ["normalized_error_m", "direct_error_m"]
    maxima = {"max_"+key: upward(max(report[key] for report in reports)) for key in keys}
    return dict(bits=bits, panels=out, total=total, **maxima)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--total", action="store_true")
    print(json.dumps(study(total=parser.parse_args().total), allow_nan=False))
