"""Strict local MSH 2.2 ASCII subset for tagged linear tetrahedra."""
import argparse
from collections import Counter
from itertools import islice
import json
from pathlib import Path
import shlex
import sys

import numpy as np


def read(text, frame, length_m):
    """Return SI geometry, original numbering, regions and outward boundary groups."""
    if not isinstance(frame, str) or not frame.strip() or not 0 < length_m < np.inf:
        raise ValueError("give a named frame and positive metres per coordinate unit")
    lines = iter(line.strip() for line in text.splitlines() if line.strip())
    sections = {}
    for header in lines:
        if header not in ("$MeshFormat", "$Nodes", "$Elements", "$PhysicalNames") or header in sections:
            raise ValueError(f"unexpected section {header}, export a mesh without extra fields")
        count = 1 if header == "$MeshFormat" else int(next(lines, ""))
        sections[header] = list(islice(lines, max(0, count)))
        if count < 1 or len(sections[header]) != count or next(lines, "") != "$End"+header[1:]:
            raise ValueError(f"invalid {header} length or end marker")
    if len(sections) != 4 or sections["$MeshFormat"][0].split() != ["2.2", "0", "8"]:
        raise ValueError("require ASCII MSH 2.2 with physical names, nodes and elements")
    names = {}
    for row in sections["$PhysicalNames"]:
        dim, tag, name = shlex.split(row)
        key = int(dim), int(tag)
        if (key[0] not in (2, 3) or key[1] <= 0 or key in names
                or not name.strip() or name in names.values()):
            raise ValueError("need unique named surface and volume groups")
        names[key] = name
    index, points = {}, []
    for row in sections["$Nodes"]:
        tag, a, b, c = row.split()
        node = int(tag)
        if node < 1 or node in index:
            raise ValueError("need distinct positive node tags")
        index[node] = len(points)
        points.append([a, b, c])
    x = np.asarray(points, float)*length_m
    if not np.isfinite(x).all():
        raise ValueError("nonfinite mesh coordinates")
    elements, cells, cell_tags, regions, faces = set(), [], [], [], {}
    for row in sections["$Elements"]:
        tag, kind, count, *data = map(int, row.split())
        if tag <= 0 or tag in elements or kind not in (2, 4) or count not in (1, 2):
            raise ValueError("use unique linear triangle/tetrahedron elements with one or two tags")
        elements.add(tag)
        dim = 2 if kind == 2 else 3
        key = dim, data[0]
        nodes = data[count:]
        if (key not in names or len(nodes) != dim+1 or len(set(nodes)) != len(nodes)
                or not all(i in index for i in nodes)):
            raise ValueError(f"invalid physical group or connectivity at element {tag}")
        ids = [index[i] for i in nodes]
        if dim == 2:
            faces.setdefault(names[key], []).append(ids)
        else:
            cells.append(ids)
            cell_tags.append(tag)
            regions.append(names[key])
    if not cells or len(np.unique(cells)) != len(x) or set(names.values()) != set(regions)|set(faces):
        raise ValueError("all nodes and named groups must be used by this solid mesh")
    tips = {}
    for tag, cell in zip(cell_tags, cells):
        p = x[cell]
        det = np.linalg.det(p[1:]-p[0])
        if not np.isfinite(det) or det <= 0:
            raise ValueError(f"nonpositive tetrahedron {tag}, check winding and scale")
        for i, tip in enumerate(cell):
            key = tuple(sorted(cell[:i]+cell[i+1:]))
            if key in tips:
                a, b, c = x[list(key)]
                n = np.cross(b-a, c-a)
                if tips[key] is None or np.sign(n @ (x[tip]-a)) == np.sign(n @ (x[tips[key]]-a)):
                    raise ValueError("nonmanifold or folded tetrahedral face")
                tips[key] = None
            else:
                tips[key] = tip
    for group in faces.values():
        for face in group:
            tip = tips.pop(tuple(sorted(face)), None)
            if tip is None:
                raise ValueError("surface elements must be unique exterior triangles")
            a,b,c = x[face]
            if np.cross(b-a, c-a) @ (x[tip]-a) > 0:
                face.reverse()
    return dict(frame=frame, length_m=length_m, nodes_m=x.tolist(), tetrahedra=cells,
                node_tags=list(index), cell_tags=cell_tags, cell_regions=regions,
                region_counts=dict(Counter(regions)), faces=faces,
                node_sets={key: np.unique(group).tolist() for key, group in faces.items()},
                unlabelled_faces=sum(i is not None for i in tips.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("--frame", required=True)
    parser.add_argument("--length-m", type=float, required=True)
    args = parser.parse_args()
    try:
        print(json.dumps(read(args.mesh.read_text(encoding="utf8"), args.frame, args.length_m),
                         allow_nan=False))
    except (OSError, ValueError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
