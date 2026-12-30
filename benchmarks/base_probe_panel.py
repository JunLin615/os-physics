"""Cover arbitrary static nonnegative response on a synthetic P1 sensor panel."""
from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.base_probe_patch import clip, cross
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
            area += measure
            mean += measure*(vertices[a]+vertices[b]+vertices[c])/3
    if area != 4*dy*dz:
        raise ValueError("panel outside the synthetic end face")
    return vertices, mean/area


def study(bits=160):
    data = request(True)
    probe = data["relative_probes"]["side"]
    free, k, m, mass, _ = _system(**data["structure"])
    square, modes = eigh(k, m)
    vectors = modes[:, COUNT:]
    exact_k, exact_m = ideal(data["structure"])
    grid = np.ix_(free, free)
    rigid = np.tile(np.eye(3), (len(mass)//3, 1))
    base = np.vectorize(lambda x: Q(str(x)), otypes=[object])(data["base_m_s2"])
    loads = -base @ (exact_m[free] @ rigid.astype(int).astype(object)).T
    force = -np.asarray(data["base_m_s2"]) @ (vectors.T @ (mass[free] @ rigid)).T
    decay = data["mass_per_s"]+data["stiffness_s"]*square[COUNT:]
    sizes = [(1, Q(1, 5)), (4, 2)]
    rows, regions = [], []
    for dy, dz in sizes:
        vertices, mean = panel(data["structure"], dy, dz)
        regions.append((len(rows), list(vertices)))
        rows.extend([mean, *vertices.values()])
    read = np.kron(np.array(rows), [0, Q(4, 5), Q(3, 5)])[:, free]
    projection = read.astype(float) @ vectors
    reports = tail_error(exact_m[grid], exact_k[grid], square, modes, COUNT,
                         data["times_s"], loads, read, force, projection,
                         decay, mass_per_s=20, stiffness_s=Q(1, 10000))
    contrasts = np.vstack((np.eye(5), [0, -1, 1, 0, 0]))
    boxes = clock_averages(square[COUNT:], decay, projection, data["times_s"], force,
                           probe["windows_s"], probe["readout"]["tau_s"], bits=bits,
                           offset_s=(0, Q(1, 50000)), rate=(Q(9999, 10000), Q(10001, 10000)),
                           contrasts=contrasts)
    results = []
    for box, report in zip(boxes, reports, strict=True):
        error = report["readout_error_m"]
        results.append([[-upward(n*error-a), upward(b+n*error)]
                        for (a, b), n in zip(box, [1]*5+[2], strict=True)])
    out = []
    for (dy, dz), (start, points) in zip(sizes, regions, strict=True):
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
                        arbitrary_m=envelope, halves_third_minus_second_m=halves,
                        contrast_vertices=[dict(yz_mm=list(map(str, p)), third_minus_second_m=x[-1])
                                           for p, x in zip(points, local, strict=True)]))
    return dict(bits=bits, panels=out)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
