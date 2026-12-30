"""Time brackets for nodal bath crossings in a fixed linear heat problem."""
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import LinearOperator, expm_multiply, splu


def consistent(cells, capacity):
    """Consistent P1 matrix for tetrahedra of equal heat capacity."""
    pattern = (np.eye(4)+1.)/20.
    rows = np.repeat(cells, 4, axis=1)
    cols = np.tile(cells, (1, 4))
    data = np.tile(pattern.ravel(), len(cells))*sum(capacity)/len(cells)
    matrix = csr_matrix((data, (rows.ravel(), cols.ravel())), shape=(len(capacity),)*2)
    if not np.allclose(matrix @ np.ones(len(capacity)), capacity, rtol=1.e-11, atol=0.):
        raise ValueError("lumped capacities inconsistent with equal heat per cell")
    return matrix


def crossings(matrix, load, capacity, top, initial, ids, duration, intervals, *, cells=None):
    """Symmetric positive conduction, fixed bath offset and lumped or consistent capacity."""
    if (type(intervals) is not int or intervals < 1 or not 0. < duration < np.inf
            or np.any(capacity <= 0.) or not np.isfinite(capacity).all()):
        raise ValueError("expected positive duration, intervals and capacity")
    free = np.setdiff1d(np.arange(len(initial)), top)
    if not np.isin(ids, free).all():
        raise ValueError("expected free nodes")
    local = np.searchsorted(free, ids)
    steady, deviations, generator, mass, solve = _propagate(
        matrix, load, capacity, top, initial, duration, intervals, cells, free)
    if solve is None:
        scale = 1./np.sqrt(capacity[free][local])
    else:
        rhs = np.zeros((len(free), len(local)))
        rhs[local, np.arange(len(local))] = 1.
        scale = np.sqrt(solve(rhs)[local, np.arange(len(local))])
    # The capacity norm of the acceleration cannot grow under the same
    # homogeneous propagator. Use the dual norm of each nodal readout.
    acceleration = generator @ (generator @ deviations[:-1].T)
    norm = np.sqrt(np.sum(acceleration*(mass @ acceleration), axis=0))
    dt = duration/intervals
    radius = norm[:, None]*scale*dt**2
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


def _propagate(matrix, load, capacity, top, initial, duration, intervals, cells, free):
    A = matrix[free][:, free]
    c = capacity[free]
    steady = splu(A.tocsc()).solve(load[free]-matrix[free][:, top] @ initial[top])
    if cells is None:
        mass = diags(c)
        generator = diags(-1./c) @ A
        solve = None
        shift = generator.diagonal().sum()
    else:
        mass = consistent(cells, capacity)[free][:, free]
        solve = splu(mass.tocsc()).solve
        generator = LinearOperator(A.shape, matvec=lambda x: -solve(A @ x),
                                   rmatvec=lambda x: -A.T @ solve(x, "T"),
                                   matmat=lambda x: -solve(A @ x), dtype=float)
        # A zero shift avoids stochastic trace estimation.
        shift = 0.
    deviations = expm_multiply(generator, initial[free]-steady, start=0.,
                                stop=duration, num=intervals+1, traceA=shift)
    return steady, deviations, generator, mass, solve


def exponential_samples(matrix, load, capacity, top, initial, duration, intervals, *, cells=None):
    """Frozen Robin heat history including fixed nodes, at positive sample times."""
    if (type(intervals) is not int or intervals < 1 or not 0. < duration < np.inf
            or np.any(capacity <= 0.) or not np.isfinite(capacity).all()):
        raise ValueError("expected positive duration, intervals and capacity")
    free = np.setdiff1d(np.arange(len(initial)), top)
    steady, deviations, *_ = _propagate(
        matrix, load, capacity, top, initial, duration, intervals, cells, free)
    values = np.tile(np.asarray(initial, float), (intervals, 1))
    values[:, free] = deviations[1:]+steady
    return values
