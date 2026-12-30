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
