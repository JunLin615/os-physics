"""Bracket integrated P2 fixture pressure independently of cut quadrature."""
import numpy as np

from .fixture_transfer import SIZE


def _children():
    eye = np.eye(3)
    a, b, c = eye
    ab, ac, bc = (a+b)/2, (a+c)/2, (b+c)/2
    return np.array([[a, ab, ac], [ab, b, bc], [ac, bc, c], [ab, bc, ac]])


def _controls(grid):
    """Symmetric matrices of triangular degree-two Bernstein coefficients."""
    a, b = grid[:-2:2, :-2:2], grid[2::2, 2::2]
    diag = grid[1::2, 1::2]
    blocks = []
    for c, ac, bc in ((grid[2::2, :-2:2], grid[1::2, :-2:2], grid[2::2, 1::2]),
                      (grid[:-2:2, 2::2], grid[:-2:2, 1::2], grid[1::2, 2::2])):
        ab = 2*diag-.5*(a+b)
        ac, bc = 2*ac-.5*(a+c), 2*bc-.5*(b+c)
        blocks.append(np.stack([a, ab, ac, ab, b, bc, ac, bc, c], axis=-1).reshape(-1, 3, 3))
    return np.vstack(blocks)


def bracket(penetration_nm, depth):
    """Bound total force on a fixed fixture trace, up to floating-point errors."""
    grid = np.asarray(penetration_nm, float)
    p = (len(grid)-1)//2 if grid.ndim == 2 else 0
    if (not p or grid.shape != (2*p+1, 4*p+1) or not np.isfinite(grid).all()
            or type(depth) is not int or depth < 0):
        raise ValueError("expected a finite P2 shoe grid and nonnegative depth")
    blocks = _controls(grid)
    # 1e12 N/m³ times nm, over the final tenth of the fixture length.
    scale = 1.e3*SIZE[0]*SIZE[1]/(10*len(blocks))
    children = _children()
    tri = np.triu_indices(3)
    resolved = 0.
    for level in range(depth+1):
        coeff = blocks[:, tri[0], tri[1]]
        positive = coeff.min(axis=1) >= 0.
        mixed = ~positive & (coeff.max(axis=1) > 0.)
        resolved += scale*coeff[positive].sum()/6
        if level == depth or not mixed.any():
            # Jensen on the triangle and pointwise convexity of max(x,0).
            values = coeff[mixed]
            lo = resolved+scale*values.mean(axis=1).clip(min=0).sum()
            hi = resolved+scale*values.clip(min=0).sum()/6
            return dict(lower_N=lo, upper_N=hi, mixed_triangles=int(mixed.sum()), depth=level)
        blocks = (children @ blocks[mixed, None] @ children.transpose(0, 2, 1)).reshape(-1, 3, 3)
        scale *= .25


def tangent(penetration_m, order=12):
    """Return force in N and active tangent in N/m in positive penetration DOFs.

    Integrate the fixed-plane P2 trace on each cut triangle. Boundary
    movement has zero first-order force contribution at zero pressure.
    """
    from scipy.sparse import coo_matrix

    from .fixture_curves import patch
    from .fixture_cuts import _restrict

    grid = np.asarray(penetration_m, float)
    p = (len(grid)-1)//2 if grid.ndim == 2 else 0
    if (not p or grid.shape != (2*p+1, 4*p+1) or not np.isfinite(grid).all()
            or type(order) is not int or order < 3):
        raise ValueError("expected finite P2 shoe grid and order >= 3")
    indices = np.arange(grid.size).reshape(grid.shape)
    # Convert P2 nodal data to the tensor grid of the same polynomial,
    # extrapolating across the diagonal only to construct its coefficients.
    transforms = []
    for side in ("lower", "upper"):
        Q = np.array([_restrict(x.reshape(3, 3), 1, 0, 0, "P1", side).ravel()
                      for x in np.eye(9)]).T
        transforms.append((side, Q))
    scale = 1.e12*SIZE[0]*SIZE[1]/(80*p*p)
    rows, cols, blocks = [], [], []
    for i in range(p):
        for j in range(2*p):
            ids = indices[2*i:2*i+3, 2*j:2*j+3].ravel()
            local = grid.ravel()[ids]
            block = np.zeros((9, 9))
            for side, Q in transforms:
                B, w = patch((Q @ local).reshape(3, 3), order, half_face=side)
                shapes = B @ Q
                block += (shapes.T*(scale*w)) @ shapes
            rows.extend(np.repeat(ids, 9))
            cols.extend(np.tile(ids, 9))
            blocks.extend(block.ravel())
    matrix = coo_matrix((blocks, (rows, cols)), shape=(grid.size, grid.size)).tocsr()
    matrix.eliminate_zeros()
    return matrix @ grid.ravel(), matrix


def cut_law(xyz, edges, plane, stop, order):
    """Build the vertical trace map for the synthetic fixture's sole one-way stop."""
    from scipy.sparse import csr_matrix
    if (stop["normal"] != [0, 0, -1] or stop["stiffness_N_m3"] != 1.e12
            or "gap_m" not in stop):
        raise ValueError("expected synthetic shoe law")
    nodes = np.vstack((xyz, xyz[np.asarray(edges)].mean(axis=1)))
    ids = np.flatnonzero((nodes[:, 2] == 0.) & (nodes[:, 0] >= .018-1.e-14))
    cells = np.rint((nodes[ids, :2]-[.018, 0.])*[2*plane/.002, 4*plane/SIZE[1]]).astype(int)
    grid = np.full((2*plane+1, 4*plane+1), -1)
    grid[tuple(cells.T)] = ids
    if len(ids) != grid.size or grid.min() < 0:
        raise ValueError("incomplete shoe trace")
    trace = csr_matrix((-np.ones(grid.size), (np.arange(grid.size), 3*grid.ravel()+2)),
                       shape=(grid.size, 3*len(nodes)))
    return trace, grid.shape, stop["gap_m"], order


def equilibrium(law, matrix, rhs, start, scale, initial, max_updates, tolerance_N):
    """Newton solve for x, with penetration evaluated at start + scale*x."""
    from scipy.sparse.linalg import spsolve
    trace, shape, gap, order = law
    x = initial.copy()
    for i in range(max_updates+1):
        grid = (trace @ (start+scale*x)-gap).reshape(shape)
        force, K = tangent(grid, order)
        residual = matrix @ x-rhs+trace.T @ force
        jac = trace.T @ K @ trace
        if np.max(abs(residual)) <= tolerance_N:
            return x, jac, residual, force.sum(), i
        if i < max_updates:
            x -= spsolve((matrix+scale*jac).tocsc(), residual, permc_spec="MMD_AT_PLUS_A")
            if not np.isfinite(x).all():
                raise ArithmeticError("invalid cut contact correction")
    raise ArithmeticError("cut contact force tolerance unresolved")


def _positive(a, b, c):
    """Integral of max(a+b*s+c*s²,0) on [0,1] by splitting real roots."""
    discriminant = b*b-4*a*c
    q = -.5*(b+np.copysign(np.sqrt(discriminant.clip(min=0)), b))
    r = np.divide(q, c, out=np.zeros_like(c), where=(discriminant >= 0) & (c != 0))
    t = np.divide(a, q, out=np.zeros_like(q), where=(discriminant >= 0) & (q != 0))
    lo, hi = np.minimum(r, t).clip(0, 1), np.maximum(r, t).clip(0, 1)
    total = np.zeros_like(a)
    for left, right in ((0., lo), (lo, hi), (hi, 1.)):
        x, h = .5*(left+right), right-left
        total += h*(a+x*(b+c*x)+c*h*h/12).clip(min=0)
    return total


def impulse(start_nm, end_nm, rate_nm_s, dt, depth):
    """Normal impulse range on a fixed P2 trace with linear-in-time velocity."""
    grids = np.asarray([start_nm, end_nm, rate_nm_s], float)
    p = (grids.shape[1]-1)//2 if grids.ndim == 3 else 0
    if (not p or grids.shape != (3, 2*p+1, 4*p+1) or not np.isfinite(grids).all()
            or type(depth) is not int or depth < 0 or not 0 < dt < np.inf):
        raise ValueError("expected three finite P2 grids, nonnegative depth and positive step")
    start, end, rate = grids
    data = np.array([_controls(g) for g in (start, dt*rate, end-start-dt*rate)])
    scale = 1.e3*dt*SIZE[0]*SIZE[1]/(10*data.shape[1])
    children = _children()
    i, j = np.triu_indices(3)

    def bounds(blocks, level):
        # Integrate the spatial Jensen bounds through all time crossings.
        coeff = blocks[:, :, i, j]
        low = _positive(*coeff.mean(axis=2))
        high = _positive(*coeff).mean(axis=1)
        if level == depth:
            return np.array([low.sum(), high.sum()])
        a, b, c = coeff
        controls = np.stack([a, a+.5*b, a+b+c])
        mixed = (controls.min(axis=(0, 2)) < 0) & (controls.max(axis=(0, 2)) > 0)
        # Uniform switching has no spatial Jensen gap.
        mixed &= np.any(np.ptp(coeff, axis=2) > 0, axis=0)
        result = np.array([low[~mixed].sum(), high[~mixed].sum()])
        # Keep memory bounded even for a front sweeping across the full face.
        selected = blocks[:, mixed]
        for k in range(0, selected.shape[1], 512):
            sub = children @ selected[:, k:k+512, None] @ children.transpose(0, 2, 1)
            result += .25*bounds(sub.reshape(3, -1, 3, 3), level+1)
        return result

    low, high = scale*bounds(data, 0)
    return dict(lower_Ns=low, upper_Ns=high, depth=depth)
