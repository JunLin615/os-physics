"""Time brackets for nodal bath crossings in a fixed linear heat problem."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply, splu


def crossings(matrix, load, capacity, top, initial, ids, duration, intervals):
    """Symmetric positive conduction, fixed bath offset and diagonal capacity."""
    if (type(intervals) is not int or intervals < 1 or not 0. < duration < np.inf
            or np.any(capacity <= 0.) or not np.isfinite(capacity).all()):
        raise ValueError("expected positive duration, intervals and capacity")
    free = np.setdiff1d(np.arange(len(initial)), top)
    if not np.isin(ids, free).all():
        raise ValueError("expected free nodes")
    local = np.searchsorted(free, ids)
    A = matrix[free][:, free]
    c = capacity[free]
    steady = splu(A.tocsc()).solve(load[free]-matrix[free][:, top] @ initial[top])
    generator = diags(-1./c) @ A
    deviations = expm_multiply(generator, initial[free]-steady, start=0.,
                                stop=duration, num=intervals+1)
    # The capacity norm of the acceleration cannot grow under the same
    # homogeneous propagator. Divide by sqrt(C_i) to bound each component.
    acceleration = generator @ (generator @ deviations[:-1].T)
    norm = np.sqrt(c @ (acceleration*acceleration))
    dt = duration/intervals
    radius = norm[:, None]/np.sqrt(c[local])*dt**2
    values = deviations[:, local]+steady[local]
    values[0] = initial[ids]
    left, right = values[:-1], values[1:]
    change = np.sign(left) != np.sign(right)
    monotone = abs(right-left) > radius/2
    bracket = change & monotone & (left != 0.) & (right != 0.)
    clear = (~change & (np.minimum(abs(left), abs(right)) > radius/8))
    clear |= ~change & monotone & (left != 0.)
    def rows(mask):
        return [dict(node=int(ids[j]), start_s=i*dt, end_s=(i+1)*dt,
                     start_K=left[i, j], end_K=right[i, j])
                for i, j in zip(*np.nonzero(mask))]
    return dict(intervals=intervals, nodes=len(ids), isolated=rows(bracket),
                unresolved=rows(~(clear | bracket)))
