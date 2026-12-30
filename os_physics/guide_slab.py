"""Transfer an insulated slab's free temperature decay to a guided coupon."""
import numpy as np

from .stop_guide import _model, _number
from .stop_guide_path import solve as contact
from .stop_motion import _table


def _joint(amplitudes, slopes, steps):
    """Integrate (cosine field - linear space-time surrogate)^2 per step."""
    from mpmath import mp
    # Keep guard digits for nearly affine fields. Work on a local context.
    ctx = mp.clone()
    ctx.dps = 50
    weights = [-2/(ctx.pi*n)**2 if n % 2 else 0 for n in range(1, amplitudes.shape[1]+1)]
    result = []
    for row, rates, a, b in zip(amplitudes[:-1], steps, slopes[:-1], slopes[1:], strict=True):
        a, b = ctx.mpf(float(a)), ctx.mpf(float(b))
        square = (a*a+a*b+b*b)/36
        for value, rate, w in zip(row, rates, weights, strict=True):
            u = ctx.mpf(float(value))
            r = ctx.mpf(float(rate))
            if not u:
                continue
            # E(r) and J(r) are the zeroth and first exponential moments.
            if not r:
                mean = norm = 1
                first = ctx.mpf('.5')
            else:
                mean = -ctx.expm1(-r)/r
                first = ctx.hyp1f1(2, 3, -r)/2 if r < 1 else (mean-ctx.exp(-r))/r
                norm = -ctx.expm1(-2*r)/(2*r)
            square += u*u*norm/2-2*w*u*(a*mean+(b-a)*first)
        if square < 0 or not ctx.isfinite(square):
            raise ArithmeticError("invalid joint thermal strain integral")
        result.append(float(ctx.sqrt(square)))
    return result


def projection(width_m, times_s, diffusivity_m2_s, axial_cte_per_K, cosine_K, *, joint=False):
    """No mean term. Coefficient n-1 multiplies cos(n pi z/W) at times_s[0]."""
    if not all(_number(x) and x > 0 for x in (width_m, diffusivity_m2_s)) or not _number(axial_cte_per_K):
        raise ValueError("positive width and diffusivity and finite axial CTE required")
    a = np.asarray(cosine_K)
    if a.ndim != 1 or len(a) < 1:
        raise ValueError("at least one slab cosine coefficient required")
    a = _table(a, a.shape, "cosine_K")
    t = np.asarray(times_s)
    if t.ndim != 1 or len(t) < 2:
        raise ValueError("at least two times required")
    t = _table(t, t.shape, "times_s")
    if np.any(np.diff(t) <= 0) or not np.isfinite(t[-1]-t[0]):
        raise ValueError("finite increasing time span required")

    n = np.arange(1, len(a)+1)
    rates = diffusivity_m2_s*(np.pi*n/width_m)**2
    amplitudes = axial_cte_per_K*a*np.exp(-np.outer(t-t[0], rates))
    slopes = amplitudes @ (-24*(n % 2)/(np.pi*n)**2)
    # Spatial projection residual of the chord between exact fields.
    residual2 = np.sum(amplitudes**2, axis=1)/2-slopes**2/12
    space = np.sqrt(np.maximum(0., .5*(residual2[1:]+residual2[:-1])))
    # Orthogonal cosine modes, each with pointwise chord error at
    # most min(1, (rate*dt)^2 x(1-x)/2) times its starting amplitude.
    factors = np.minimum(1., np.outer(np.diff(t), rates)**2/np.sqrt(120.))
    time = np.linalg.norm(amplitudes[:-1]*factors, axis=1)/np.sqrt(2.)
    if type(joint) is not bool:
        raise ValueError("joint must be a boolean")
    if joint:
        error = _joint(amplitudes, slopes, np.outer(np.diff(t), rates))
        return dict(axial_gradient_z_per_m=(slopes/width_m).tolist(),
                    spatial_rms=space.tolist(), temporal_rms=time.tolist(),
                    joint_rms=error, axial_strain_error_rms=error.copy())
    return dict(axial_gradient_z_per_m=(slopes/width_m).tolist(),
                spatial_rms=space.tolist(), temporal_rms=time.tolist(),
                axial_strain_error_rms=(space+time).tolist())


def spectrum(width_m, z_m, delta_K, modes):
    """Cosine coefficients and a spatial RMS remainder for a linear spline."""
    if not _number(width_m) or width_m <= 0 or type(modes) is not int or modes < 1:
        raise ValueError("positive width and positive integer modes required")
    z = np.asarray(z_m)
    if z.ndim != 1 or len(z) < 2:
        raise ValueError("at least two profile depths required")
    z = _table(z, z.shape, "z_m")
    temperature = _table(delta_K, z.shape, "delta_K")
    if z[0] != 0. or z[-1] != width_m or not np.all(np.diff(z) > 0.):
        raise ValueError("increasing profile depths from zero through width_m required")
    h = np.diff(z)/width_m
    center = (z[1:]/width_m+z[:-1]/width_m)/2
    change = np.diff(temperature)
    mean = h @ (temperature[:-1]+change/2)
    # Integrate by parts once, then integrate sine over each segment.
    n = np.arange(1, modes+1)
    k = n*np.pi
    average = np.sin(np.outer(k, center))*np.sinc(np.outer(n, h)/2)
    coefficients = -2*(average @ change)/k
    # A second integration by parts gives the absolute coefficient
    # majorant 2 V/(n pi)^2, including both boundary slopes.
    variation = abs(np.diff(np.r_[0., change/h, 0.])).sum()
    bound = variation*np.sqrt(2/3)/(np.pi**2*modes**1.5)
    return dict(mean_K=float(mean), cosine_K=coefficients.tolist(), initial_tail_rms_K=float(bound))


def _decay(rate, t):
    exponent = 2*rate*np.diff(t)
    mean = np.divide(-np.expm1(-exponent), exponent, out=np.ones_like(exponent), where=exponent > 0.)
    return np.exp(-rate*(t[:-1]-t[0]))*np.sqrt(mean)


def _profile_error(profile, errors, slow, t):
    """Bound whole-profile uncertainty, separating the conserved mean."""
    if not isinstance(errors, dict) or set(errors)-{"mean_K"} != {"node_K", "curvature_K_m2"}:
        raise ValueError("profile_error requires node_K and curvature_K_m2 and optionally mean_K")
    z = np.asarray(profile["z_m"], float)
    h = np.diff(z)
    node = _table(errors["node_K"], z.shape, "node_K", True)
    curve = _table(errors["curvature_K_m2"], h.shape, "curvature_K_m2", True)*h**2
    a, b = node[:-1], node[1:]
    # Integral of ((1-x)a + xb + curve*x*(1-x)/2)^2 on [0,1].
    square = h @ ((a*a+a*b+b*b)/3+curve*(a+b)/12+curve**2/120)/z[-1]
    mean = h @ ((a+b)/2+curve/12)/z[-1]
    if "mean_K" in errors:
        if not _number(errors["mean_K"]) or errors["mean_K"] < 0.:
            raise ValueError("nonnegative mean_K required")
        mean = min(mean, errors["mean_K"])
    return np.sqrt(mean**2+max(0., square-mean**2)*_decay(slow, t)**2)


def _diffusivity_error(width, values, nominal, ends, t):
    """Spatial RMS from the largest per-mode decay change at either endpoint."""
    k2 = (np.arange(1, len(values)+1)*np.pi/width)**2
    elapsed = t-t[0]
    envelope = np.zeros(len(t)-1)
    for diffusivity in ends:
        if diffusivity == nominal:
            continue
        low = min(diffusivity, nominal)
        diff = abs(diffusivity-nominal)
        peak = np.log1p(diff/low)/diff
        arg = np.clip(peak, np.outer(elapsed[:-1], k2), np.outer(elapsed[1:], k2))
        change = np.exp(-low*arg)*(-np.expm1(-diff*arg))
        envelope = np.maximum(envelope, np.linalg.norm(change*values, axis=1)/np.sqrt(2.))
    return envelope


def solve(length_m, width_m, E_Pa, stiffness_N_m3, normal, times_s, load_N, skew_m, free_m,
          diffusivity_m2_s, axial_cte_per_K, cosine_K=None, *, initial_profile=None, nu=0., elastic_range=None,
          stiffness_range_N_m3=None, degree=4, pixels=32, panels=8, guide_min_N_m3=None,
          profile_error=None, diffusivity_range_m2_s=None, joint=False):
    """One-way heat to quasistatic contact, with piecewise linear external driving."""
    if (initial_profile is None) == (cosine_K is None):
        raise ValueError("choose cosine_K or initial_profile")
    if initial_profile is not None:
        if not isinstance(initial_profile, dict) or set(initial_profile) != {"z_m", "delta_K", "modes"}:
            raise ValueError("initial_profile needs z_m, delta_K and modes")
        profile = spectrum(width_m, **initial_profile)
        cosine_K = profile["cosine_K"]
    data = projection(width_m, times_s, diffusivity_m2_s, axial_cte_per_K, cosine_K, joint=joint)
    t = np.asarray(times_s, float)
    slow = diffusivity_m2_s
    if diffusivity_range_m2_s is not None:
        limits = _table(diffusivity_range_m2_s, (2,), "diffusivity_range_m2_s")
        if not 0. < limits[0] <= diffusivity_m2_s <= limits[1]:
            raise ValueError("diffusivity range must be positive and contain nominal value")
        slow = limits[0]
        change = abs(axial_cte_per_K)*_diffusivity_error(width_m, cosine_K, diffusivity_m2_s, limits, t)
        data.update(diffusivity_rms=change.tolist(),
                    axial_strain_error_rms=(change+data["axial_strain_error_rms"]).tolist())
    if profile_error is not None:
        if initial_profile is None:
            raise ValueError("profile_error requires initial_profile")
        error = abs(axial_cte_per_K)*_profile_error(initial_profile, profile_error, slow*(np.pi/width_m)**2, t)
        data.update(profile_error_rms=error.tolist(),
                    axial_strain_error_rms=(error+data["axial_strain_error_rms"]).tolist())
    if initial_profile is not None:
        model, _ = _model(length_m, width_m, E_Pa, stiffness_N_m3, normal, nu,
                          elastic_range, stiffness_range_N_m3, guide_min_N_m3)
        motion = model.nx*length_m*axial_cte_per_K*profile["mean_K"]
        free_m = _table(free_m, t.shape, "free_m")+motion
        rate = slow*(np.pi*(len(cosine_K)+1)/width_m)**2
        tail = abs(axial_cte_per_K)*profile["initial_tail_rms_K"]*_decay(rate, t)
        data.update(profile=profile, mean_motion_m=motion, tail_rms=tail.tolist(),
                    axial_strain_error_rms=(tail+data["axial_strain_error_rms"]).tolist())
    history = dict(load_N=load_N, skew_m=skew_m, free_m=free_m,
                   axial_strain_gradient_per_m=[[0., value] for value in data["axial_gradient_z_per_m"]])
    result = contact(length_m, width_m, E_Pa, stiffness_N_m3, normal, times_s, [history],
                     nu=nu, elastic_range=elastic_range, stiffness_range_N_m3=stiffness_range_N_m3,
                     degree=degree, pixels=pixels, panels=panels,
                     guide_min_N_m3=guide_min_N_m3, axial_strain_error_rms=data["axial_strain_error_rms"])
    return dict(**result, thermal=data)
