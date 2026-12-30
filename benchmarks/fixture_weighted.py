"""Force-weighted positive temperature averaging on a Q1 contact trace."""
import numpy as np
from scipy.sparse import csr_matrix, diags

from .fixture_flux import L, W


def average(points, force, H, plane):
    """Return Q1 contact shapes, lumped forces, nodal pressure and thermal averages.

    Unloaded trace nodes carry zero force and have no temperature estimate.
    """
    from .fixture_feedback import _shoe_readout

    if (type(plane) is not int or plane < 1 or force.shape != (len(points),)
            or H.shape[0] != len(points) or np.any(force < 0)
            or not np.isfinite(force).all() or not np.isfinite(points).all()
            or points.shape != (len(points), 3)
            or np.any(points < [.9*L-1e-14, -1e-14, 0.])
            or np.any(points > [L+1e-14, W+1e-14, 0.])):
        raise ValueError("expected finite nonnegative loads on the bottom shoe")
    nx, ny = 10*plane, 2*plane
    nodes = np.arange((nx+1)*(ny+1)).reshape(ny+1, nx+1)[:, 9*plane:].ravel()
    selector = csr_matrix((np.ones(len(nodes)), (nodes, np.arange(len(nodes)))),
                          shape=((nx+1)*(ny+1), len(nodes)))
    Q = _shoe_readout(points.clip([.9*L, 0., 0.], [L, W, 0.]), (nx, ny, 0),
                      selector)
    # At an outer edge the cell coordinate can exceed one by roundoff.
    Q.data = Q.data.clip(0.)
    Q = diags(1./np.asarray(Q.sum(axis=1)).ravel()) @ Q
    d = Q.T @ force
    area = np.full((ny+1, plane+1), (L/nx)*(W/ny))
    area[[0, -1], :] *= .5
    area[:, [0, -1]] *= .5
    # Normalize individual quadrature weights before multiplying by H.
    R = Q.T.multiply(force).tocoo()
    R.eliminate_zeros()
    R.data /= d[R.row]
    return Q, d, d/area.ravel(), R.tocsr() @ H


def diagnostics(Q, d, pressure, B, force, H, excess, points):
    """Compare with direct P1 on the same pressure quadrature (bath excess in K)."""
    t, u = H @ excess, B @ excess
    watts = .4*force*(Q @ u)
    error = watts-.4*force*t
    samples = Q.tocoo()
    variance = .4*np.sum(force[samples.row]*samples.data*(t[samples.row]-u[samples.col])**2)
    dissipation = .4*d @ (u*u)
    return dict(active_nodes=int(np.count_nonzero(d)), min_pressure_Pa=float(pressure.min()),
                max_pressure_Pa=float(pressure.max()), force_error_N=d.sum()-force.sum(),
                min_weight=float(B.data.min(initial=0.)),
                power_error_W=error.sum(), local_l1_W=abs(error).sum(),
                reversed_abs_W=abs(watts[t*watts < 0.]).sum(),
                moment_error_Wm=(error @ points).tolist(),
                return_l1_W=float(abs(B.T @ (.4*d*u)-H.T @ watts).sum()),
                dissipation_WK=dissipation, lost_WK=variance,
                closure_WK=.4*force @ (t*t)-dissipation-variance)
