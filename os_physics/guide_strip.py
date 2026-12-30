"""Bound continuous pressure and impulse at fixed tensor displacement degree."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.linalg import cho_factor, cho_solve

from ._guide_ritz import basis, elasticity
from ._guide_stress import _cells, _pixel_energy, _without_translation
from .stop_guide import _model, _number, _pressure_ranges, _summary


def _spring(p, model, guide, span):
    def gram(left, right):
        x, w = leggauss(p+1)
        phi = basis(left+(x+1)*(right-left)/2, p)[0]
        return phi.T @ (phi*(w*model.width*(right-left)/4)[:, None])

    return guide*np.kron(gram(-1., 1.), gram(*span))


def response(p, model, guide, span, skew_m, *, volume=False):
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
    if volume:
        coefficients = np.zeros_like(rhs)
        coefficients[free] = solution
        return solution[np.searchsorted(free, end)], coefficients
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
          nu=0., degree=4, pixels=32, panels=32, iterations=40, guide_edge_error_m=None, continuum=False,
          readouts=None, backing_error=None, shear_transfer=False):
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
    core = guide_z_m
    outer = span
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
    if type(shear_transfer) is not bool or (shear_transfer and not continuum):
        raise ValueError("shear_transfer requires continuum=True and a boolean")
    if readouts is not None and not continuum:
        raise ValueError("readouts requires continuum=True")
    if type(continuum) is not bool or (continuum and p < 3):
        raise ValueError("continuum must be boolean and needs degree >= 3 when enabled")
    if backing_error is not None:
        if not continuum:
            raise ValueError("backing_error requires continuum=True")
        _validate_backing(backing_error, guide_N_m3)
    result = response(p, model, guide_N_m3, span, skew_m, volume=continuum)
    if continuum:
        result, volume = result
    x, w = leggauss(p+1)
    phi = basis(x, p)[0]
    traction = phi.T @ (w*(1+x)/2)
    force = load_N*np.kron(traction, traction)
    # Condense to the normal trace. The axial load enters only x.
    m = len(force)
    trace = np.hstack((model.nx*np.eye(m), model.ny*np.eye(m)))
    base = trace @ (result[:, 0]+result[:, 1:m+1] @ force)
    compliance = trace @ result[:, 1:] @ trace.T
    cells = _cells(x, pixels)
    avg = cells @ phi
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
    pixel_variance,_ = _pixel_energy(x,w/2,cells,W)
    variance = pixel_variance(phi @ _without_translation(coefficients) @ phi.T)
    arm = W*((np.arange(pixels)+.5)/pixels-.5)
    moments = []
    for cell, exact in ((1., 1.), (arm[:, None], W*x[:, None]/2), (arm, W*x/2)):
        moments.append(area*np.sum(cell*(target-K*d/2), axis=(1,2))
                       +K/2*np.sum(weights*exact*field, axis=(1,2)))
    values, square = _pressure_ranges(d[None], np.stack(moments, axis=1)[None],
                                      bulk[None], variance[None], W, K, None)
    radius = 2*H*np.sqrt(square).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    if continuum:
        actions = -loads(q) @ trace
        actions[:, :m] += force
        u = (volume[:, 0]+actions @ volume[:, 1:].T).reshape(len(q), 3, -1)
        slip = result[m:, 0]+actions @ result[m:, 1:].T
        slip = slip.reshape(-1,p+1,p+1)
        slip[:, :2, :2] -= [-skew_m/2, skew_m/2]
        extra["continuum"] = _continuum(
            p, model, guide_N_m3, core, outer, load_N, H, u, slip, d, moments, variance, readouts, field, backing_error, shear_transfer)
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


def _continuum(p, model, guide, core, outer, load, H, u, slip, d, moments, variance, readouts, field, backing_error, shear_transfer):
    """Choose an equilibrated field with zero transverse end shear."""
    from ._guide_stress import elastic, metric, space

    L, W, K = model.length, model.width, model.stiffness
    count = d.shape[-1]
    area = (W/count)**2
    edges = np.linspace(0., W, count+1)
    inside = (edges[:-1] >= core[0]) & (edges[1:] <= core[1])
    # Cancel transverse pressure pointwise by a static guide reaction.
    # If no transverse load is needed, every pixel is admissible.
    keep = inside | (model.ny == 0.)
    active = np.where(keep, d, np.minimum(d, 0.))
    q = K*np.maximum(active, 0.)
    missing = d-active
    # Outside the common guide strip set q=0, retaining positive
    # penetration in the pressure error e. The pixel slack is unchanged.
    variance = variance+area*np.sum(missing**2, axis=(1,2))
    arm = W*((np.arange(count)+.5)/count-.5)
    centered = np.stack([v-K/2*area*np.sum(missing*r, axis=(1,2))
                         for v,r in zip(moments,(1.,arm[:,None],arm))],axis=1)

    x, scale, remainder = space(p, model, free_end=True)
    w = leggauss(len(x))[1]/2
    avg = _cells(x,count)
    back = avg.T/(count*w[:,None])
    projected = back @ q @ back.T
    _,pressure_tail = _pixel_energy(x,w,avg,W)
    tail = pressure_tail(q)
    traction = load/W**2*np.outer(1+x,1+x)
    bulk = []
    for coeff, pressure, error in zip(u, projected, tail):
        residual = elastic(x,p,coeff,model)
        residual[0] -= np.tile((traction-model.nx*pressure).ravel(), len(x))
        defect = remainder((scale*metric(residual,model.nu)).ravel())
        bulk.append(defect @ defect+model.nx**2*L/model.modulus*error)

    # Squared difference of trial and static foundation tractions / guide.
    # Integrating slip over the cover only adds nonnegative squares.
    flat = slip.reshape(len(slip),-1)
    spring = _spring(p, model, guide, outer)
    transverse = model.ny*q
    means = avg @ basis(x,p)[0]
    mismatch = np.sum((flat @ spring)*flat,axis=1)+area*np.sum(
        transverse*(transverse/guide+2*(means @ slip @ means.T)),axis=(1,2))
    mismatch = np.maximum(0., mismatch)
    if backing_error is not None:
        ss = np.sum((flat @ spring)*flat,axis=1)/guide
        rr = area*np.sum(transverse**2,axis=(1,2))
        sr = area*np.sum(transverse*(means @ slip @ means.T),axis=(1,2))
        covered = W**2*(outer[1]-outer[0])/2
        mismatch = np.maximum(mismatch,_backing(ss,rr,sr,covered,guide,backing_error))
    values, square = _pressure_ranges(active[None], centered[None],
                                     (bulk+mismatch)[None], variance[None], W, K, None)
    radius = 2*H*np.sqrt(square).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    report = _summary(2*H*values, radius, W)
    if shear_transfer:
        from ._guide_transfer import transfer
        if not inside.any():
            raise ValueError("shear transfer needs a whole column in the common strip")
        report["shear_transfer"] = transfer(
            p, model, guide, outer, load, H, u, slip, active, missing, centered, variance,
            inside, field, x, scale, remainder, backing_error)
    if backing_error is not None:
        report["backing_error"] = dict(backing_error)
    _offsets(report, 2*H*values, radius, W)
    if readouts is not None:
        from ._guide_observation import observations
        report["observations"] = observations(readouts, W, 2*H, q+K*missing/2,
                                               K*np.maximum(-active,0.), square, 2*H*values[0],
                                               smooth=(K*field/2, K*d/2))
    return dict(covered_columns=int(inside.sum()), max_bulk_J=float(max(bulk)),
                max_guide_J=float(mismatch.max()), **report)


def _validate_backing(spec, guide):
    if not isinstance(spec,dict) or not spec or set(spec)-{"range_N_m3","spatial","motion_rms_m"}:
        raise ValueError("backing_error accepts range_N_m3, spatial and motion_rms_m")
    interval = spec.get("range_N_m3",[guide,guide])
    if (not isinstance(interval,(list,tuple)) or len(interval)!=2 or not all(map(_number,interval))
            or not 0 < interval[0] <= guide <= interval[1]):
        raise ValueError("positive guide range containing nominal value required")
    if type(spec.get("spatial",False)) is not bool:
        raise ValueError("spatial must be boolean")
    rms = spec.get("motion_rms_m",0.)
    if not _number(rms) or rms < 0:
        raise ValueError("nonnegative backing motion RMS required")


def _backing(ss,rr,sr,covered,guide,spec):
    """Bound integral of G s² + 2sr + r²/G for slip s and static reaction r."""
    lo,hi = spec.get("range_N_m3",(guide,guide))
    if spec.get("spatial",False):
        # Endpoint maximum inside the integral. Bound the absolute
        # difference by factoring s²-r²/(lo*hi) before Cauchy-Schwarz.
        scale = np.sqrt(lo)*np.sqrt(hi)
        norm = ss+rr/scale/scale
        cross = 2*sr/scale
        product = np.sqrt(np.maximum(0.,norm-cross))*np.sqrt(np.maximum(0.,norm+cross))
        upper = (lo+hi)*norm/2+2*sr+(hi-lo)*product/2
        upper = np.minimum(upper,hi*ss+2*sr+rr/lo)
    else:
        upper = np.maximum(lo*ss+rr/lo,hi*ss+rr/hi)+2*sr
    radius = np.sqrt(hi*covered)*spec.get("motion_rms_m",0.)
    return (np.sqrt(np.maximum(0.,upper))+radius)**2


def _offsets(report, values, radius, W):
    if report["offset_m"] is not None:
        # The same pressure error drives force and moment. Test against
        # arm - c, whose squared mean is W²/12 + c², and solve for c.
        force, *first = values[0]
        delta = (force-radius[0])*(force+radius[0])
        offsets = []
        for moment in first:
            center = force*moment/delta
            spread = radius[0]*np.sqrt(moment**2+delta*W**2/12)/delta
            offsets.append([max(-W/2, float(center-spread)), min(W/2, float(center+spread))])
        report["offset_m"] = offsets
