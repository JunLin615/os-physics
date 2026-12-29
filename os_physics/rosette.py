"""Generalized least squares for coplanar small-strain rosettes."""
import numpy as np


def solve(frame, source, axes, directions, readings, covariance, radius_sigma,
          angle_covariance_rad2=None):
    """Recover [e11, e22, gamma12] in two prescribed orthonormal frame directions."""
    basis = np.asarray(axes,float)
    grid = np.asarray(directions,float)
    y = np.asarray(readings,float)
    noise = np.asarray(covariance,float)
    n = len(grid)
    if (not all(isinstance(v,str) and v.strip() for v in (frame,source))
            or not 0 < radius_sigma < np.inf or n < 1
            or basis.shape != (2,3) or grid.shape != (n,3) or y.shape != (n,)
            or noise.shape != (n,n) or not all(np.isfinite(a).all() for a in (basis,grid,y,noise))):
        raise ValueError("check frame, source, two axes, grid readings, covariance and radius_sigma")
    if not np.allclose(basis @ basis.T,np.eye(2),atol=1e-10,rtol=0):
        raise ValueError("need two orthonormal reference axes")
    norms = np.linalg.norm(grid,axis=1)
    if np.any(norms == 0) or not np.isfinite(norms).all():
        raise ValueError("need nonzero gauge directions")
    unit = grid/norms[:,None]
    if np.max(abs(unit @ np.cross(*basis))) > 1e-10:
        raise ValueError("gauge directions must lie in reference plane")
    if not np.allclose(noise,noise.T,atol=0,rtol=1e-12):
        raise ValueError("need symmetric strain covariance")
    try:
        lower = np.linalg.cholesky(noise)
    except np.linalg.LinAlgError as exc:
        raise ValueError("need positive definite strain covariance") from exc
    if angle_covariance_rad2 is not None:
        angles = np.asarray(angle_covariance_rad2, float)
        if (angles.shape != (n,n) or not np.isfinite(angles).all()
                or not np.allclose(angles,angles.T,atol=0,rtol=1e-12)):
            raise ValueError("need symmetric n by n angle covariance")
        values, vectors = np.linalg.eigh(angles)
        if values[0] < -n*np.finfo(float).eps*max(abs(values)):
            raise ValueError("need positive semidefinite angle covariance")
        factor = vectors * np.sqrt(np.maximum(values, 0))
    c,s = (unit @ basis.T).T
    design = np.column_stack((c*c,s*s,c*s))
    weighted = np.linalg.solve(lower,design)
    u,singular,v = np.linalg.svd(weighted,full_matrices=n<3)
    rank = int(np.count_nonzero(singular > max(weighted.shape)*np.finfo(float).eps*singular[0]))
    gain = (v[:rank].T/singular[:rank]) @ u[:,:rank].T
    estimate = gain @ np.linalg.solve(lower,y)
    residual = y-design @ estimate
    scaled = np.linalg.solve(lower,residual)
    result = dict(frame=frame, source=source, axes=basis.tolist(), rank=rank,
                  nullspace=v[rank:].tolist(), residual=residual.tolist(), dof=n-rank,
                  chi_square=float(scaled @ scaled), singular_values=singular.tolist(),
                  strain=None, covariance=None, principal=None)
    if rank < 3:
        return result
    cov = gain @ gain.T
    if angle_covariance_rad2 is not None:
        # Differentiate A.T W (y - A x) = 0 at fixed readings and weights.
        derivative = np.column_stack((-2*c*s,2*c*s,c*c-s*s))
        wr = np.linalg.solve(lower.T,scaled)
        influence = np.linalg.solve(lower.T,gain.T).T
        jac = (cov @ derivative.T)*wr - influence*(derivative @ estimate)
        propagated = jac @ factor
        contribution = propagated @ propagated.T
        result.update(reading_covariance=cov.tolist(),
                      angle_jacobian_per_rad=jac.tolist(),
                      angle_contribution=contribution.tolist())
        cov = cov + contribution
    contrast = np.array([[1.,-1.,0.],[0.,0.,1.]])
    difference = contrast @ estimate
    radius = radius_sigma*np.sqrt(np.linalg.eigvalsh(contrast @ cov @ contrast.T)[-1])
    gap = np.linalg.norm(difference)
    mean = .5*(estimate[0]+estimate[1])
    angle = bound = direction = None
    if gap > radius:
        angle = float(.5*np.arctan2(difference[1],difference[0]))
        bound = float(.5*np.arcsin(radius/gap))
        direction = (np.cos(angle)*basis[0]+np.sin(angle)*basis[1]).tolist()
    result.update(strain=estimate.tolist(),covariance=cov.tolist(),
                  principal=dict(maximum=float(mean+gap/2),minimum=float(mean-gap/2),
                                 contrast_radius=float(radius),radius_sigma=radius_sigma,
                                 angle_rad=angle,axis=direction,angle_bound_rad=bound))
    return result
