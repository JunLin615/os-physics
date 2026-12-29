"""Closed annular solids with an identified seam and outward facets."""
import numpy as np
from . import mesh


def solve(shape, inner_m, outer_m, height_m, frame, origin_m=(0, 0, 0), start_rad=0.):
    """Radial, angular and axial brick counts around a global +z axis."""
    if (len(shape) != 3 or any(type(n) is not int or n < 1 for n in shape) or shape[1] < 3
            or not 0 < inner_m < outer_m < np.inf or not 0 < height_m < np.inf
            or not np.isfinite(start_rad)):
        raise ValueError("use positive radii inner_m < outer_m, height_m and at least three sectors")
    origin = np.asarray(origin_m, float)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("provide finite xyz origin_m at the base center")
    nr, nt, nz = shape
    reference = mesh.solve(shape, [outer_m-inner_m, 2*np.pi, height_m], frame)
    ids = np.arange(len(reference["nodes_m"])).reshape((nz+1, nt+1, nr+1))
    kept = ids[:, :-1].ravel()
    remap = np.arange(len(kept)).reshape(nz+1, nt, nr+1)
    remap = np.concatenate((remap, remap[:, :1]), axis=1).ravel()
    r, angle, z = np.array(reference["nodes_m"])[kept].T
    r += inner_m
    angle += start_rad % (2*np.pi)
    x = origin+np.column_stack((r*np.cos(angle), r*np.sin(angle), z))
    cells = remap[reference["tetrahedra"]]
    volume = np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]])/6
    if not np.isfinite(volume).all() or min(volume) <= 0:
        raise ValueError("lost positive cell volumes, check scale and origin")
    faces, node_sets = {}, {}
    for old, new in (("x-", "inner"), ("x+", "outer"), ("z-", "z-"), ("z+", "z+")):
        patch = remap[reference["faces"][old]]
        faces[new] = patch.tolist()
        node_sets[new] = np.unique(patch).tolist()
    return dict(frame=frame, nodes_m=x.tolist(), tetrahedra=cells.tolist(), shape=list(shape),
                faces=faces, node_sets=node_sets, origin_m=origin.tolist(), start_rad=start_rad,
                inner_m=inner_m, outer_m=outer_m, height_m=height_m,
                volume_m3=float(volume.sum()),
                circular_volume_m3=float(np.pi*(outer_m-inner_m)*(outer_m+inner_m)*height_m))
