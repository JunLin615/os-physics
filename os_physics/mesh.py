"""Conforming six-tetrahedron subdivision of axis-aligned bricks."""
import numpy as np


def solve(shape, size_m, frame, origin_m=(0, 0, 0), mirror_axes="", axis_fractions=None):
    """Mesh a cuboid. Return right-handed tetrahedra and outward face triangles."""
    if len(shape) != 3 or any(type(n) is not int or n <= 0 for n in shape):
        raise ValueError("shape requires three positive integer brick counts")
    if not isinstance(frame, str) or not frame.strip():
        raise ValueError("frame requires a coordinate system name")
    size = np.asarray(size_m, float)
    origin = np.asarray(origin_m, float)
    if (size.shape != (3,) or origin.shape != (3,) or not np.isfinite(origin).all()
            or not np.isfinite(size).all() or np.any(size <= 0)):
        raise ValueError("provide finite xyz origin_m and positive xyz size_m")

    if (not isinstance(mirror_axes, str) or len(set(mirror_axes)) != len(mirror_axes)
            or any(a not in "xyz" or shape["xyz".index(a)] % 2 for a in mirror_axes)):
        raise ValueError("mirror_axes requires distinct xyz letters and even counts on those axes")
    nx, ny, nz = shape
    dims = (nx+1, ny+1, nz+1)
    ids = np.arange((nx+1)*(ny+1)*(nz+1)).reshape(dims, order="F")
    axes = [np.linspace(a, a+b, n+1) for a, b, n in zip(origin, size, shape)]
    custom = {}
    if axis_fractions is not None:
        if not isinstance(axis_fractions, dict) or set(axis_fractions)-set("xyz"):
            raise ValueError("axis_fractions must map x, y or z to normalized coordinates")
        for name, values in axis_fractions.items():
            i = "xyz".index(name)
            points = np.asarray(values)
            if (points.dtype.kind not in "iuf" or points.shape != (shape[i]+1,)
                    or points[0] != 0 or points[-1] != 1 or not np.isfinite(points).all()
                    or np.any(points[1:] <= points[:-1])):
                raise ValueError(f"axis_fractions {name} needs increasing coordinates from 0 to 1")
            if name in mirror_axes and not np.allclose(points+points[::-1], 1., rtol=0., atol=1e-14):
                raise ValueError(f"mirror axis {name} needs symmetric coordinates")
            axes[i] = origin[i]+size[i]*points.astype(float)
            custom[name] = points.tolist()
    if any(not np.isfinite(axis).all() or np.any(np.diff(axis) <= 0) for axis in axes):
        raise ValueError("grid spacing lost at this origin, use a closer reference frame")
    nodes = np.column_stack([grid.ravel(order="F") for grid in
                             np.meshgrid(*axes, indexing="ij")])

    # By default all bricks share the same low-to-high body diagonal. For each cyclic
    # pair of directions make two positive tetrahedra from the two paths
    # through the corresponding square to that diagonal.
    base = ids[:-1, :-1, :-1].ravel(order="F")
    strides = (1, nx+1, (nx+1)*(ny+1))
    diagonal = sum(strides)
    def connect(corners, template, directions):
        if not mirror_axes:
            return corners[:, None, None] + template
        # Flip local bits on upper-half bricks. Adjacent bricks sharing
        # a face always agree on the two tangential flips.
        ids = corners[:, None, None] + template
        odd = np.zeros(len(corners), dtype=bool)
        for axis in directions:
            if "xyz"[axis] not in mirror_axes:
                continue
            stride = strides[axis]
            upper = (corners//stride) % dims[axis] >= shape[axis]//2
            bit = (template//stride) % dims[axis]
            ids[upper] += stride*(1 - 2*bit)
            odd ^= upper
        ids[odd, :, :2] = ids[odd, :, 1::-1]
        return ids

    offsets = []
    faces, node_sets = {}, {}
    for axis, label in enumerate("xyz"):
        u, v = strides[(axis+1) % 3], strides[(axis+2) % 3]
        offsets.extend([[0, u, u+v, diagonal], [0, u+v, v, diagonal]])
        for side, index in (("-", 0), ("+", -1)):
            key = label + side
            plane = np.take(ids, index, axis=axis)
            node_sets[key] = np.sort(plane.ravel()).tolist()
            corners = plane[:-1, :-1].ravel(order="F")
            triangles = np.array([[0, u, u+v], [0, u+v, v]])
            if side == "-":
                triangles = triangles[:, ::-1]
            directions = ((axis+1) % 3, (axis+2) % 3)
            faces[key] = connect(corners, triangles, directions).reshape(-1, 3).tolist()
    cells = connect(base, np.array(offsets), range(3)).reshape(-1, 4)
    return dict(nodes_m=nodes.tolist(), tetrahedra=cells.tolist(), frame=frame,
                faces=faces, node_sets=node_sets, shape=list(shape),
                size_m=size.tolist(), origin_m=origin.tolist(),
                **({"axis_fractions": custom} if custom else {}),
                **({"mirror_axes": mirror_axes} if mirror_axes else {}))


def refinement(shape, factor):
    """CSR P1 prolongation for uniformly nested default cuboid tetrahedra.

    Map node values from shape to factor*shape with identical origin,
    extents and orientation. Excludes mirrored or graded meshes.
    """
    from scipy.sparse import csr_matrix

    if (len(shape) != 3 or any(type(n) is not int or n < 1 for n in shape)
            or type(factor) is not int or factor < 1):
        raise ValueError("positive integer brick counts and refinement factor required")
    n = np.array(shape)
    size = n*factor+1
    points = np.indices(size).reshape(3, -1, order="F").T
    base = np.minimum(points//factor, n-1)
    fractions = points-base*factor
    # Sort fractional coordinates to follow the containing tetrahedron's
    # monotone vertex path along the three axes from the brick origin.
    order = np.argsort(-fractions, axis=1)
    sorted_values = np.take_along_axis(fractions, order, axis=1)
    bary = -np.diff(sorted_values, axis=1, prepend=factor, append=0)/factor
    strides = np.array([1, n[0]+1, (n[0]+1)*(n[1]+1)])
    corners = (base @ strides)[:, None]+np.column_stack(
        (np.zeros(len(base), int), np.cumsum(strides[order], axis=1)))
    matrix = csr_matrix((bary.ravel(), corners.ravel(), 4*np.arange(len(base)+1)),
                        shape=(len(base), int(np.prod(n+1))))
    matrix.eliminate_zeros()
    return matrix


def restriction(shape, factor, fine_capacity_J_K):
    """Conservative temperature averaging on nested default tetrahedral grids.

    Supply coarse brick counts and fine lumped heat capacities. Return
    (CSR temperature restriction, coarse capacities in J/K). Use the
    returned capacities in the coarse energy ledger.
    """
    from scipy.sparse import diags

    P, mass, coarse = _capacities(shape, factor, fine_capacity_J_K)
    return (diags(1/coarse) @ P.T @ diags(mass)).tocsr(), coarse


def _capacities(shape, factor, fine_capacity_J_K):
    P = refinement(shape, factor)
    mass = np.asarray(fine_capacity_J_K, float)
    if mass.shape != (P.shape[0],) or not np.isfinite(mass).all() or np.any(mass <= 0):
        raise ValueError("one positive finite heat capacity per fine node required")
    coarse = P.T @ mass
    if not np.isfinite(coarse).all() or np.any(coarse <= 0):
        raise ValueError("invalid aggregated capacities")
    return P, mass, coarse


def temperature_projection(shape, factor, fine_capacity_J_K):
    """Return a reusable fine-to-coarse P1 projector and coarse capacities.

    Same grid and capacity conventions as restriction. Preserves coarse
    fields and total heat, but may introduce new extrema.
    """
    from scipy.sparse import diags
    from . import _sparse

    P, mass, coarse = _capacities(shape, factor, fine_capacity_J_K)
    weighted = P.T @ diags(mass)
    solve = _sparse.factor(weighted @ P, "ill-conditioned capacity projection")

    def project(temperature_K):
        fine = np.asarray(temperature_K, float)
        if fine.shape != mass.shape or not np.isfinite(fine).all():
            raise ValueError("one finite temperature per fine node required")
        return solve(weighted @ fine)

    return project, coarse
