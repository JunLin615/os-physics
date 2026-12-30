"""Transfer an insulated slab's free temperature decay to a guided coupon."""
import numpy as np

from .stop_guide import _number
from .stop_guide_path import solve as contact
from .stop_motion import _table


def projection(width_m, times_s, diffusivity_m2_s, axial_cte_per_K, cosine_K):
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
    return dict(axial_gradient_z_per_m=(slopes/width_m).tolist(),
                spatial_rms=space.tolist(), temporal_rms=time.tolist(),
                axial_strain_error_rms=(space+time).tolist())


def solve(length_m, width_m, E_Pa, stiffness_N_m3, normal, times_s, load_N, skew_m, free_m,
          diffusivity_m2_s, axial_cte_per_K, cosine_K, *, nu=0., elastic_range=None,
          stiffness_range_N_m3=None, degree=4, pixels=32, panels=8, guide_min_N_m3=None):
    """One-way heat to quasistatic contact, with piecewise linear external driving."""
    data = projection(width_m, times_s, diffusivity_m2_s, axial_cte_per_K, cosine_K)
    history = dict(load_N=load_N, skew_m=skew_m, free_m=free_m,
                   axial_strain_gradient_per_m=[[0., value] for value in data["axial_gradient_z_per_m"]])
    result = contact(length_m, width_m, E_Pa, stiffness_N_m3, normal, times_s, [history],
                     nu=nu, elastic_range=elastic_range, stiffness_range_N_m3=stiffness_range_N_m3,
                     degree=degree, pixels=pixels, panels=panels,
                     guide_min_N_m3=guide_min_N_m3, axial_strain_error_rms=data["axial_strain_error_rms"])
    return dict(**result, thermal=data)
