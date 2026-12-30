"""Galerkin dynamics following a step in tangential foundation stiffness."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve, expm, solve

from .guide_bow import _kinematic, tensor
from .stop_guide import _number
from .stop_motion import _table


def matrices(case, thermal_degree=1, lateral_degree=0, *, density=2700., heat_capacity=2.4e6,
             conductivity=150., film=1e4, after=None, patches=None):
    """SI Galerkin matrices with even lateral and full thickness thermal modes."""
    if type(thermal_degree) is not int or thermal_degree < 1:
        raise ValueError("positive integer thermal degree required")
    if type(lateral_degree) is not int or lateral_degree < 0 or lateral_degree % 2:
        raise ValueError("nonnegative even lateral degree required")
    p = case["degree"]
    L, H = case["width_m"], case["thickness_m"]
    E, nu = case["E_Pa"], case["nu"]
    x, w = np.polynomial.legendre.leggauss(max(p, thermal_degree, lateral_degree)+1)
    w /= 2
    volume = L**2*H*tensor(w, w, w)
    e, u = (np.concatenate(group, axis=2) for group in zip(*_kinematic(x, p, H/L)))
    e /= L
    div = e[:3].sum(axis=0)
    mass = density*sum(v.T @ (volume[:, None]*v) for v in u)
    bulk = E*nu/((1+nu)*(1-2*nu))*(div.T @ (volume[:, None]*div))
    for i, v in enumerate(e):
        bulk += E/(1+nu)*(1 if i < 3 else 2)*(v.T @ (volume[:, None]*v))

    # Evaluate displacement traces on the two sprung faces.
    n = len(x)
    V = np.polynomial.legendre.legvander
    trace = V([-1., 1.], n-1) @ np.linalg.inv(V(x, n-1))
    faces = np.einsum("ij,kljm->kilm", trace, u.reshape(3, n*n, n, -1))
    area = L**2*tensor(w, w)

    def stiffness(shear):
        total = bulk.copy()
        for component, springs in zip(faces, [shear, shear, case["normal_N_m3"]]):
            for v, k in zip(component, springs):
                total += k*(v.T @ (area[:, None]*v))
        return total

    if patches is None:
        weights = -15./L*tensor(w, w)*np.repeat(3*x*x-1, n)
    else:
        # The face is a polynomial. Interpolate its values at the Gauss
        # points of each rectangle, then integrate the physical means.
        d, width, height = patches
        inverse = np.linalg.inv(V(x, n-1))

        def mean(center, span):
            return w @ V(2*center+span*x, n-1) @ inverse

        # Evaluate the centered difference divided by d as a finite
        # Taylor sum. Subtracting the three means loses narrow spans.
        difference = np.zeros(n)
        coeff = inverse
        factor = 1.
        for j in range(1, n):
            coeff = np.polynomial.legendre.legder(coeff)
            factor *= (2 if j == 1 else 2*d)/j
            if j % 2 == 0:
                difference -= 2*factor*(w @ V(width*x, n-j-1) @ coeff)
        weights = tensor(difference, mean(0, height))/L
    sensor = weights @ faces[2, 1]
    # Pj-P(j-2) vanishes on both faces, with derivative (2j-1) P(j-1).
    hats = np.column_stack((1-x, 1+x))/2
    values = V(x, thermal_degree)
    vertical = np.column_stack((hats, values[:, 2:]-values[:, :-2]))
    lateral = V(x, lateral_degree)[:, ::2]
    plane = tensor(lateral, lateral)
    shapes = tensor(plane, vertical)
    coupling = E*case["alpha_per_K"]/(1-2*nu)*(div.T @ (volume[:, None]*shapes))
    capacity = heat_capacity*(shapes.T @ (volume[:, None]*shapes))
    # Robin loss acts only on the z faces. The lateral walls are insulated.
    through = np.zeros((thermal_degree+1, thermal_degree+1))
    through[:2, :2] = conductivity/H*np.array([[1., -1.], [-1., 1.]])+film*np.eye(2)
    j = np.arange(2, thermal_degree+1)
    through[j, j] = conductivity/H*4*(2*j-1)
    conductance = tensor(plane.T @ (area[:, None]*plane), through)
    if lateral_degree:
        deriv = np.polynomial.legendre.legder(np.eye(lateral_degree+1))[:, ::2]
        slope = 2/L*(V(x, lateral_degree-1) @ deriv)
        gradients = (tensor(slope, lateral), tensor(lateral, slope))
        planar = sum(g.T @ (area[:, None]*g) for g in gradients)
        conductance += conductivity*H*tensor(planar, vertical.T @ (w[:, None]*vertical))
    shear = case["tangent_N_m3"]
    return mass, stiffness(shear), stiffness(shear[::-1] if after is None else after), coupling, capacity, conductance, sensor


def transient(case, feedback=True, swap=True, check=False, thermal_degree=1, lateral_degree=0,
              *, assembly=matrices, reference=293.15, damping=1e6, ends_us=(.25, 1., 4.), observe=None):
    """Propagate deviations from the initial equilibrium in microseconds."""
    M, old, new, B, C, G, sensor = assembly(case, thermal_degree, lateral_degree)
    initial_K = np.r_[case["delta_K"], np.zeros(len(C)-2)]
    if not swap:
        new = old
    force = B @ initial_K
    start = solve(old, force, assume_a="pos")
    final = solve(new, force, assume_a="pos")
    n = len(start)
    # Displacement unit 10 nm, velocity unit 0.01 m/s, temperature unit 1 mK.
    # Last coordinate integrates the deviation in microradians over microseconds.
    x = slice(0, n)
    v = slice(n, 2*n)
    t = slice(2*n, 2*n+len(C))
    # Retain a constant forcing coordinate. Integrating relative to the
    # final state and adding a static offset loses short-window changes.
    integrals = slice(t.stop, t.stop+(0 if observe is None else len(observe.rows)))
    A = np.zeros((integrals.stop+2, integrals.stop+2))
    if observe is not None:
        A[integrals, t] = observe.rows
    A[x, v] = np.eye(n)
    A[v, x] = -1e-12*solve(M, new, assume_a="pos")
    A[v, v] = -1e-6*damping*np.eye(n)
    A[v, t] = 1e-7*solve(M, B, assume_a="pos")
    A[t, t] = -1e-6*solve(C, G, assume_a="pos")
    if feedback:
        A[t, v] = -1e-5*reference*solve(C, B.T, assume_a="pos")
    A[v, -2] = 1e-4*solve(M, (old-new) @ start, assume_a="pos")
    A[-1, x] = .01*sensor
    state = np.zeros(len(A))
    state[-2] = 1.

    def energy(y):
        offset = y[x]*1e-8+(start-final)
        return float((offset @ new @ offset + 1e-4*y[v] @ M @ y[v]
                      + 1e-6*y[t] @ C @ y[t]/reference)/2)

    result = dict(initial_rad=float(sensor @ start), final_static_rad=float(sensor @ final),
                  initial_deviation_J=energy(state),
                  switch_work_J=float(.5*start @ (new-old) @ start), windows=[])
    left = 0.
    for right in ends_us:
        h = right-left
        state[integrals] = 0.
        state[-1] = 0.
        propagated = expm(A*h) @ state
        row = dict(window_us=[left, right], mean_change_rad=float(propagated[-1])*1e-6/h,
                   end_delta_K=(propagated[t][:2]*.001).tolist(), end_deviation_J=energy(propagated))
        if observe is not None:
            row["end_patch_delta_K"] = observe(propagated[t]*.001)
            row["mean_patch_delta_K"] = observe.pack(propagated[integrals]*.001/h)
        if thermal_degree > 1:
            row["end_bubbles_K"] = (propagated[t][2:thermal_degree+1]*.001).tolist()
        if check and not left:
            # Absolute SI coordinates and applied loads, no equilibrium shift.
            mass, capacity = cho_factor(M), cho_factor(C)

            def rates(_, y):
                rhs = B @ y[t] - new @ y[x]
                acceleration = cho_solve(mass, rhs) - damping*y[v]
                heat = G @ (initial_K - y[t])
                if feedback:
                    heat -= reference*B.T @ y[v]
                return np.r_[y[v], acceleration, cho_solve(capacity, heat),
                             sensor @ (y[x]-start)]

            initial = np.r_[start, np.zeros(n), initial_K, 0.]
            ivp = solve_ivp(rates, (0., h*1e-6), initial, method="DOP853", rtol=1e-10,
                            atol=np.r_[np.full(n, 1e-19), np.full(n, 1e-12), np.full(len(C), 1e-12), 1e-21])
            if not ivp.success:
                raise ArithmeticError(ivp.message)
            row["integrated_change_rad"] = float(ivp.y[-1, -1])*1e6/h
        result["windows"].append(row)
        state = propagated
        left = right
    return result


def response(case, patches, spec):
    """Matched coupled and frozen temperature runs on one mechanical space."""
    positive = {"density_kg_m3", "capacity_J_m3_K", "conductivity_W_m_K", "reference_K"}
    nonnegative = {"film_W_m2_K", "mass_per_s"}
    nodal = isinstance(spec, dict) and "grid" in spec
    spatial = {"grid"} if nodal else {"thermal_degree", "lateral_degree"}
    keys = positive | nonnegative | {"tangent_N_m3", "ends_us"} | spatial
    optional = {"duration_us", "rtol", "patch_temperature", "split_feedback"}
    if not isinstance(spec, dict) or set(spec)-optional != keys:
        raise ValueError(f"switch requires {sorted(keys)} with optional {sorted(optional)}")
    read = spec.get("patch_temperature", False)
    if type(read) is not bool or (read and patches is None):
        raise ValueError("patch_temperature must be boolean and needs patches_m when enabled")
    duration = spec.get("duration_us", 0.)
    if not _number(duration) or duration < 0:
        raise ValueError("nonnegative finite duration_us required")
    split = spec.get("split_feedback", False)
    if type(split) is not bool or (split and not duration):
        raise ValueError("split_feedback must be boolean and requires a positive duration_us when enabled")
    rtol = spec.get("rtol", 1e-9)
    if "rtol" in spec and (not duration or not _number(rtol) or not 100*np.finfo(float).eps <= rtol < 1):
        raise ValueError("rtol requires positive duration and 100 eps <= rtol < 1")
    for key in positive | nonnegative:
        value = spec[key]
        if not _number(value) or value < 0 or (key in positive and not value):
            raise ValueError(f"invalid switch {key}")
    ends = spec["ends_us"]
    if (not isinstance(ends, (tuple, list)) or not ends or not all(map(_number, ends))
            or any(a >= b for a, b in zip([0., *ends[:-1]], ends))):
        raise ValueError("ends_us must contain strictly increasing positive times")
    after = _table(spec["tangent_N_m3"], (2,), "switch tangent_N_m3", True)
    if nodal:
        from ._bow_elements import matrices as elements
        forms = elements(case, spec["grid"], after, spec)
        # Keep face means only. Global Legendre center and bubble
        # postprocessing does not apply to the nodal thermal basis.
        q, r = 1, 0
    else:
        q, r = spec["thermal_degree"], spec["lateral_degree"]
        forms = matrices(case, q, r, density=spec["density_kg_m3"], heat_capacity=spec["capacity_J_m3_K"],
                         conductivity=spec["conductivity_W_m_K"], film=spec["film_W_m2_K"],
                         after=after, patches=patches)
    vertical = 0
    if split:
        if nodal:
            from ._bow_elements import triple
            grid = spec["grid"]
            vertical = 1+triple(grid["heat_cells"])[2]*triple(grid["heat_order"], order=True)[2]
        else:
            vertical = q+1
    runs = dict(grid=dict(spec['grid'])) if nodal else {}
    observe = None
    if read:
        from ._bow_patch_rows import temperature
        observe = temperature(spec.get("grid"), case["width_m"], case["patches_m"], q, r)
    for name in ("coupled", "frozen"):
        settings = dict(feedback=name=="coupled", thermal_degree=q, lateral_degree=r,
                        assembly=lambda *_: forms, reference=spec["reference_K"],
                        damping=spec["mass_per_s"], ends_us=ends, observe=observe)
        if duration:
            from ._bow_ramp import integrate
            runs[name] = integrate(case, duration, rtol=rtol,
                                   vertical=vertical if name == "coupled" else 0, **settings)
        else:
            runs[name] = transient(case, **settings)
    runs["feedback_rad"] = [a["mean_change_rad"]-b["mean_change_rad"]
                            for a, b in zip(runs["coupled"]["windows"],
                                            runs["frozen"]["windows"], strict=True)]
    return runs
