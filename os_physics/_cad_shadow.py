"""Parallel-ray shadows using affine half-spaces on each P1 receiver."""
import numpy as np

from ._halfplane import clip


def blockers(x, faces, direction):
    ids = np.asarray(faces)
    if (ids.ndim != 2 or ids.shape[1] != 3 or ids.dtype.kind not in "iu"
            or not ids.size or ids.min() < 0 or ids.max() >= len(x)):
        raise ValueError("provide valid blocking triangles")
    a, b, c = x[ids].transpose(1, 0, 2)
    u, v = b-a, c-a
    normals = np.cross(u, v)
    lengths = np.linalg.norm(normals, axis=1)
    if np.any(lengths == 0):
        raise ValueError("degenerate blocking triangle")
    # A projected edge has zero area. Exclude numerically grazing faces.
    mask = abs(normals @ direction) > 32*np.finfo(float).eps*lengths
    matrices = np.stack([u, v, np.broadcast_to(direction, u.shape)], axis=2)
    return np.sort(ids[mask]), a[mask], np.linalg.inv(matrices[mask])


def visible(polygon, tri, a, u, v, obstacles):
    """Subtract convex shadows in sequence, including partial overlaps."""
    ids, origins, inverse = obstacles
    # Receiver a+r*u+s*v = blocker origin+i*edge1+j*edge2+t*ray.
    # The four positive affine forms are i,j,1-i-j and upstream depth t.
    forms = np.empty((len(ids), 4, 3))
    forms[:, :3, 0] = np.einsum("ijk,ik->ij", inverse, a-origins)
    forms[:, :3, 1:] = inverse @ np.column_stack((u, v))
    forms[:, 3] = np.array([1., 0., 0.])-forms[:, 0]-forms[:, 1]
    maxima = forms[:, :, 0] + np.maximum(0, forms[:, :, 1:].max(axis=2))
    possible = np.all(maxima > 0, axis=1) & np.any(ids != np.sort(tri), axis=1)
    pieces = [polygon]
    for planes in forms[possible]:
        remainder = []
        for poly in pieces:
            fragments = []
            inside = poly
            for plane in planes:
                outside = clip(inside, *-plane)
                if len(outside) >= 3:
                    fragments.append(outside)
                inside = clip(inside, *plane)
                if len(inside) < 3:
                    break
            if len(inside) < 3:
                remainder.append(poly)
            else:
                remainder.extend(fragments)
        pieces = remainder
        if not pieces:
            break
    return pieces
