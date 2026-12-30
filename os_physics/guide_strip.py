"""Bound continuous pressure and impulse at fixed tensor displacement degree."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.linalg import cho_factor, cho_solve

from ._guide_ritz import basis, elasticity
from ._guide_stress import _cells
from .stop_guide import _model, _number, _pressure_ranges, _summary


def _spring(p, model, guide, span):
    def gram(left, right):
        x, w = leggauss(p+1)
        phi = basis(left+(x+1)*(right-left)/2, p)[0]
        return phi.T @ (phi*(w*model.width*(right-left)/4)[:, None])

    return guide*np.kron(gram(-1., 1.), gram(*span))


def response(p, model, guide, span, skew_m):
    """End x,y response to skew and trace loads. Span is on [-1,1]."""
    bulk, (ix, iy, iz) = elasticity(p, model)
    x, y = ix[1].ravel(), iy[1].ravel()
    free = np.setdiff1d(np.arange(len(bulk)), np.r_[ix[0].ravel(), iz[:, :, 0].ravel()])
    spring = _spring(p, model, guide, span)
    bulk[np.ix_(y, y)] += spring
    backing = np.zeros((p+1, p+1))
    backing[:2, :2] = [-skew_m/2, skew_m/2]
    end = np.r_[x, y]
    rhs = np.zeros((len(bulk), 1+len(end)))
    rhs[y, 0] = spring @ backing.ravel()
    rhs[end, 1:] = np.eye(len(end))
    solution = cho_solve(cho_factor(bulk[np.ix_(free, free)]), rhs[free])
    return solution[np.searchsorted(free, end)]


def _edge_residual(p, model, guide, span, skew, inner, outer, residual, slip):
    """Bound a dual residual norm over a positive-semidefinite strip interval."""
    minimum = response(p, model, guide, inner, skew)[:, 1:]
    root = np.linalg.cholesky(minimum)

    def strips(small, large):
        return (_spring(p, model, guide, (large[0], small[0]))+
                _spring(p, model, guide, (small[1], large[1])))

    add = strips(span, outer)
    remove = strips(inner, span)
    edge = add+remove
    m = slip.shape[1]
    centered = residual.copy()
    centered[:, m:] += .5*slip @ (add-remove)
    nominal = np.linalg.norm(centered @ root, axis=1)
    # In the edge metric the centered uncertainty is a contraction / 2.
    largest = np.linalg.eigvalsh(root[m:].T @ edge @ root[m:])[-1]
    square = np.maximum(0., np.sum((slip @ edge)*slip, axis=1))
    return (nominal+.5*np.sqrt(max(0., largest)*square))**2, root


def solve(length_m, width_m, E_Pa, stiffness_N_m3, normal, peak_m, fall_m_s2,
          half_window_s, load_N, skew_m, guide_N_m3, guide_z_m, *,
          nu=0., degree=4, pixels=32, panels=32, iterations=40, guide_edge_error_m=None):
    """Parabolic normal drive centered at zero. Covers only the stated window."""
    W, K, H, p = width_m, stiffness_N_m3, half_window_s, degree
    model, _ = _model(length_m, W, E_Pa, K, normal, nu, None, None)
    if not all(type(i) is int and i >= 1 for i in (p, pixels, panels, iterations)):
        raise ValueError("positive integer degree, pixels, panels and iterations required")
    if not all(_number(i) for i in (load_N, skew_m, peak_m)) or not all(
            _number(i) and i > 0 for i in (guide_N_m3, H, fall_m_s2)):
        raise ValueError("finite load, skew and peak, positive guide stiffness, window and fall required")
    if (not isinstance(guide_z_m, (list, tuple)) or len(guide_z_m) != 2
            or not all(map(_number, guide_z_m)) or not 0 <= guide_z_m[0] < guide_z_m[1] <= W):
        raise ValueError("guide_z_m must span a positive strip within the end")
    span = [2*z/W-1 for z in guide_z_m]
    extra = {}
    uncertain = False
    if guide_edge_error_m is not None:
        errors = guide_edge_error_m
        if (not isinstance(errors, (list, tuple)) or len(errors) != 2
                or not all(_number(e) and e >= 0 for e in errors)):
            raise ValueError("guide_edge_error_m needs two nonnegative edge errors")
        a, b = guide_z_m
        core = [a+errors[0], b-errors[1]]
        cover = [max(0., a-errors[0]), min(W, b+errors[1])]
        inner, outer = [[2*z/W-1 for z in row] for row in (core, cover)]
        if inner[0] >= inner[1]:
            raise ValueError("guide edge errors must leave a positive common strip")
        extra.update(guide_core_m=core, guide_cover_m=cover)
        uncertain = any(errors)
    result = response(p, model, guide_N_m3, span, skew_m)
    x, w = leggauss(p+1)
    phi = basis(x, p)[0]
    traction = phi.T @ (w*(1+x)/2)
    force = load_N*np.kron(traction, traction)
    # Condense to the normal trace. The axial load enters only x.
    m = len(force)
    trace = np.hstack((model.nx*np.eye(m), model.ny*np.eye(m)))
    base = trace @ (result[:, 0]+result[:, 1:m+1] @ force)
    compliance = trace @ result[:, 1:] @ trace.T
    avg = _cells(x, pixels) @ phi
    gram = avg.T @ avg
    area = (W/pixels)**2
    root = np.linalg.cholesky(compliance)
    rho = K*area*np.linalg.eigvalsh(root.T @ np.kron(gram, gram) @ root)[-1]
    step = 2/(2+rho)
    pulse = peak_m-fall_m_s2*np.linspace(0., H, panels+1)**2
    q = np.zeros((panels+1, pixels, pixels))

    def loads(values):
        return area*(avg.T @ values @ avg).reshape(len(values), -1)

    for i in range(iterations+1):
        coefficients = (base-loads(q) @ compliance.T).reshape(-1, p+1, p+1)
        d = pulse[:, None, None]+avg @ coefficients @ avg.T
        target = K*np.maximum(d, 0.)
        if i < iterations:
            q = np.maximum(0., (1-step)*q+step*(K*d))
    # Difference between the equilibrating trial loads and projected
    # pressure enters via the dual norm of the elastic residual.
    residual = loads(target-q)
    bulk = np.sum((residual @ root)**2, axis=1)
    if uncertain:
        backing = np.zeros((p+1,p+1))
        backing[:2, :2] = [-skew_m/2, skew_m/2]
        detached_slip = result[m:,0]+result[m:,1:m+1] @ force-backing.ravel()
        slip = detached_slip-loads(q) @ trace @ result[m:,1:].T
        # Include the detached trial as one additional row for a tail test.
        errors2, soft_root = _edge_residual(
            p, model, guide_N_m3, span, skew_m, inner, outer,
            np.vstack((residual @ trace, np.zeros(2*m))), np.vstack((slip, detached_slip)))
        bulk = errors2[:-1]
    field = pulse[:, None, None]+phi @ coefficients @ phi.T
    weights = W**2*np.outer(w,w)/4
    variance = np.maximum(0., np.sum(field**2*weights, axis=(1,2))-area*np.sum(d**2, axis=(1,2)))
    arm = W*((np.arange(pixels)+.5)/pixels-.5)
    moments = []
    for cell, exact in ((1., 1.), (arm[:, None], W*x[:, None]/2), (arm, W*x/2)):
        moments.append(area*np.sum(cell*(target-K*d/2), axis=(1,2))
                       +K/2*np.sum(weights*exact*field, axis=(1,2)))
    values, square = _pressure_ranges(d[None], np.stack(moments, axis=1)[None],
                                      bulk[None], variance[None], W, K, None)
    radius = 2*H*np.sqrt(square).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    inv = np.linalg.inv(legvander(x,p))
    detached = inv @ (phi @ base.reshape(p+1,p+1) @ phi.T) @ inv.T
    detached[0,0] += pulse[-1]
    upper = detached[0,0]+abs(detached).sum()-abs(detached[0,0])
    if uncertain:
        extra["nominal_detached_end_upper_m"] = float(upper)
        # Transform the energy-scaled normal trace into a Legendre
        # expansion. Each basis product has absolute value at most one.
        transform = inv @ phi
        coefficients = np.kron(transform, transform) @ trace @ soft_root
        upper += np.sqrt(errors2[-1])*np.linalg.norm(coefficients, axis=1).sum()
    return dict(**extra, degree=p, pixels=pixels, panels=panels, iterations=iterations,
                time_range_s=[-H,H], guide_z_m=list(guide_z_m),
                detached_end_upper_m=float(upper), max_residual_compliance_J=float(bulk.max()),
                **_summary(2*H*values, radius, W))
