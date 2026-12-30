"""Compare unwrapped optical path changes at surveyed coordinates with correlated errors."""
import csv
import io

import numpy as np

from . import solve as model


def _contrast_fit(design, difference, sigma, modes):
    """High dynamic range GLS with small dense systems in calibration space."""
    from mpmath import mp

    # Carry guard digits for covariance and residual variance subtraction.
    ctx = mp.clone()
    largest = max([max(sigma)] + [max(abs(v)) for v in modes])
    spread = np.log10(largest)-np.log10(min(sigma))
    ctx.dps = 50+int(4*spread)
    a = ctx.matrix(design.tolist()) if design.shape[1] else None
    y = ctx.matrix(difference.tolist())
    # Uniform piston cannot reduce the rank of the relative geometry.
    common = sum(ctx.mpf(float(v[0]))**2 for v in modes if np.all(v == v[0]))
    signed = [v for v in modes if np.any(v != v[0])]
    u = ctx.matrix(np.array(signed).T.tolist()) if signed else ctx.zeros(len(y), 1)
    scale = [ctx.mpf(float(v)) for v in sigma]
    for i, s in enumerate(scale):
        u[i,:] = u[i,:]/s
        y[i] /= s
        if a is not None:
            a[i,:] = a[i,:]/s
    # In independent-noise units, apply (I + U Uᵀ)⁻¹ via Woodbury.
    inverse = (ctx.eye(u.cols)+u.T*u)**-1

    def weight(x):
        return x-u*(inverse*(u.T*x))

    raw = (y.T*weight(y))[0]
    if common:
        axis = ctx.matrix([1/s for s in scale])
        w = weight(axis)
        raw -= (y.T*w)[0]**2/(1/common+(axis.T*w)[0])
    residual = y
    datum = {}
    var = [s*s*(1+(u[i,:]*u[i,:].T)[0]) for i, s in enumerate(scale)]
    if a is not None:
        gram = a.T*weight(a)
        eigen = ctx.eigsy(gram, eigvals_only=True)
        if eigen[0] <= ctx.mpf("1e-24")*eigen[a.cols-1]:
            raise ValueError("unresolved datum, check survey spread and collinearity")
        cov = gram**-1
        fitted = cov*(a.T*weight(y))
        residual = y-a*fitted
        for i, s in enumerate(scale):
            var[i] -= s*s*(a[i,:]*cov*a[i,:].T)[0]
        cov[0,0] += common
        datum = dict(piston_m=float(fitted[0]), path_gradient=list(map(float, fitted))[1:],
                     covariance=[[float(v) for v in row] for row in cov.tolist()])
    else:
        var = [v+common for v in var]
    chi = raw if a is None else (residual.T*weight(residual))[0]
    return dict(raw_chi_square=float(raw), chi_square=float(chi),
                datum=datum, residual_m=[float(r*s) for r,s in zip(residual, scale)],
                residual_sigma_m=[float(ctx.sqrt(max(0,v))) for v in var])


def solve(window, frame, wavelength_m, csv_text, source, kind, shared_m=None, remove="none"):
    """Fit an optional datum to measured-minus-predicted changes by generalized least squares."""
    if (window.get("kind") != "transmission" or window.get("frame") != frame
            or window["wavelength_m"] != wavelength_m or window.get("gaussian") is not None
            or window.get("xy_m") is not None or window.get("weights") is not None):
        raise ValueError("supply an unsampled transmission window with matching frame and wavelength")
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic","measured")
            or remove not in ("none","piston","plane")):
        raise ValueError("provide source, synthetic or measured kind and remove none, piston or plane")
    try:
        header,*rows = csv.reader(io.StringIO(csv_text.strip()), strict=True)
    except (ValueError,csv.Error) as exc:
        raise ValueError("invalid survey CSV") from exc
    if (header != ["id","x_m","y_m","change_m","sigma_m"] or not rows
            or any(len(r) != 5 for r in rows)):
        raise ValueError("use id,x_m,y_m,change_m,sigma_m followed by complete observations")
    ids = [r[0].strip() for r in rows]
    data = np.asarray([r[1:] for r in rows],float)
    if (not all(ids) or len(set(ids)) != len(ids) or not np.isfinite(data).all()
            or min(data[:,3]) <= 0):
        raise ValueError("use unique IDs, finite readings and positive independent sigma_m")
    xy, values, sigma = data[:,:2], data[:,2], data[:,3]
    center = xy.mean(axis=0)
    columns = {"none":0,"piston":1,"plane":3}[remove]
    if len(ids) <= columns:
        raise ValueError("need residual degrees of freedom after datum removal")
    modes = []
    common_variance = 0.
    for label, term in (shared_m or {}).items():
        if not label.strip() or set(term) != set(ids):
            raise ValueError("each shared calibration mode needs one response per id")
        vector = np.asarray([term[i] for i in ids],float)
        if vector.shape != sigma.shape or not np.isfinite(vector).all():
            raise ValueError("use finite signed shared shifts in m")
        modes.append(vector)
    prediction = model(dict(window, xy_m=xy.tolist()))
    predicted = np.array([s["path_change_m"] for s in prediction["samples"]])
    difference = values-predicted
    design = np.column_stack((np.ones(len(ids)),xy-center))[:,:columns]
    metadata = dict(source=source, kind=kind, frame=frame, wavelength_m=wavelength_m,
                    ids=ids, xy_m=xy.tolist(), predicted_m=predicted.tolist(),
                    raw_m=difference.tolist(), remove=remove, dof=len(ids)-columns)
    def extended():
        result = _contrast_fit(design, difference, sigma, modes)
        if columns:
            result["datum"]["center_m"] = center.tolist()
        return dict(metadata, **result, rms_m=float(np.sqrt(np.mean(np.square(result["residual_m"])))))

    # Protect both covariance formation and fitted residual subtraction.
    switch = np.finfo(float).eps**(-.25)
    if ((columns and max(sigma) > min(sigma)*switch)
            or any(np.any(v != v[0]) and np.max(abs(v)) > min(sigma)*switch
                   for v in modes)):
        return extended()
    covariance = np.diag(sigma**2)
    for vector in modes:
        # A uniform random piston lies exactly in the fitted design.
        # Keep it out of C so sigma² survives even when it is below
        # one ULP of the common variance. Never round near-uniform modes.
        if np.all(vector == vector[0]):
            common_variance += float(vector[0])**2
        else:
            covariance += np.outer(vector,vector)
    try:
        lower = np.linalg.cholesky(covariance)
    except np.linalg.LinAlgError as exc:
        raise ValueError("unresolved survey covariance, check uncertainty scales") from exc
    whitened = np.linalg.solve(lower,difference)
    raw_chi_square = float(whitened @ whitened)
    if common_variance:
        # In whitened coordinates only the common direction changes
        # variance. A subtractive Woodbury quadratic loses the small tail.
        axis = np.linalg.solve(lower, np.ones_like(values))
        length = np.linalg.norm(axis)
        axis /= length
        amplitude = axis @ whitened
        remainder = whitened-amplitude*axis
        adjusted = amplitude/np.hypot(1., np.sqrt(common_variance)*length)
        raw_chi_square = float(remainder @ remainder + adjusted**2)
    correction = np.zeros_like(values)
    datum = {}
    variance = np.diag(covariance).copy()
    if columns:
        operator = np.linalg.solve(lower, design)
        u,s,v = np.linalg.svd(operator,full_matrices=False)
        if s[-1] <= s[0]*1e-12:
            raise ValueError("unresolved datum, check survey spread and collinearity")
        gain = v.T/s
        fitted = gain @ (u.T @ whitened)
        correction = design @ fitted
        projected = design @ gain
        variance -= (projected**2).sum(axis=1)
        if np.any(variance < np.diag(covariance)*np.sqrt(np.finfo(float).eps)):
            return extended()
        fitted_covariance = gain @ gain.T
        fitted_covariance[0,0] += common_variance
        datum = dict(center_m=center.tolist(), piston_m=float(fitted[0]),
                     path_gradient=fitted[1:].tolist(), covariance=fitted_covariance.tolist())
    else:
        variance += common_variance
    residual = difference-correction
    scaled = np.linalg.solve(lower,residual)
    return dict(metadata, datum=datum,
                raw_chi_square=raw_chi_square,
                residual_m=residual.tolist(), residual_sigma_m=np.sqrt(np.maximum(variance,0)).tolist(),
                chi_square=float(scaled @ scaled) if columns else raw_chi_square,
                rms_m=float(np.sqrt(np.mean(residual**2))))
