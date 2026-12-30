"""Switch the tangential foundations under an initially steady thermal bow."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve, expm, solve

from os_physics import solve as static
from os_physics.guide_bow import _kinematic, tensor


def matrices(case, thermal_degree=1, lateral_degree=0):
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
    mass = 2700.*sum(v.T @ (volume[:, None]*v) for v in u)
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

    sensor = (-15./L*tensor(w, w)*np.repeat(3*x*x-1, n)) @ faces[2, 1]
    # Pj-P(j-2) vanishes on both faces, with derivative (2j-1) P(j-1).
    hats = np.column_stack((1-x, 1+x))/2
    values = V(x, thermal_degree)
    vertical = np.column_stack((hats, values[:, 2:]-values[:, :-2]))
    lateral = V(x, lateral_degree)[:, ::2]
    plane = tensor(lateral, lateral)
    shapes = tensor(plane, vertical)
    coupling = E*case["alpha_per_K"]/(1-2*nu)*(div.T @ (volume[:, None]*shapes))
    capacity = 2.4e6*(shapes.T @ (volume[:, None]*shapes))
    # Robin loss acts only on the z faces. The lateral walls are insulated.
    through = np.zeros((thermal_degree+1, thermal_degree+1))
    through[:2, :2] = 150./H*np.array([[1., -1.], [-1., 1.]])+1e4*np.eye(2)
    j = np.arange(2, thermal_degree+1)
    through[j, j] = 150./H*4*(2*j-1)
    conductance = tensor(plane.T @ (area[:, None]*plane), through)
    if lateral_degree:
        deriv = np.polynomial.legendre.legder(np.eye(lateral_degree+1))[:, ::2]
        slope = 2/L*(V(x, lateral_degree-1) @ deriv)
        gradients = (tensor(slope, lateral), tensor(lateral, slope))
        planar = sum(g.T @ (area[:, None]*g) for g in gradients)
        conductance += 150.*H*tensor(planar, vertical.T @ (w[:, None]*vertical))
    shear = case["tangent_N_m3"]
    return mass, stiffness(shear), stiffness(shear[::-1]), coupling, capacity, conductance, sensor


def transient(case, feedback=True, swap=True, check=False, thermal_degree=1, lateral_degree=0,
              *, assembly=matrices):
    """Propagate deviations from the final equilibrium in microseconds."""
    M, old, new, B, C, G, sensor = assembly(case, thermal_degree, lateral_degree)
    initial_K = np.r_[case["delta_K"], np.zeros(len(C)-2)]
    if not swap:
        new = old
    force = B @ initial_K
    start = solve(old, force, assume_a="pos")
    final = solve(new, force, assume_a="pos")
    reference = 293.15
    n = len(start)
    # Displacement unit 10 nm, velocity unit 0.01 m/s, temperature unit 1 mK.
    # Last coordinate integrates the deviation in microradians over microseconds.
    x = slice(0, n)
    v = slice(n, 2*n)
    t = slice(2*n, 2*n+len(C))
    A = np.zeros((2*n+len(C)+1, 2*n+len(C)+1))
    A[x, v] = np.eye(n)
    A[v, x] = -1e-12*solve(M, new, assume_a="pos")
    A[v, v] = -np.eye(n)
    A[v, t] = 1e-7*solve(M, B, assume_a="pos")
    A[t, t] = -1e-6*solve(C, G, assume_a="pos")
    if feedback:
        A[t, v] = -1e-5*reference*solve(C, B.T, assume_a="pos")
    A[-1, x] = .01*sensor
    state = np.zeros(len(A))
    state[x] = (start-final)*1e8

    def energy(y):
        return float((1e-16*y[x] @ new @ y[x] + 1e-4*y[v] @ M @ y[v]
                      + 1e-6*y[t] @ C @ y[t]/reference)/2)

    result = dict(initial_rad=float(sensor @ start), final_static_rad=float(sensor @ final),
                  initial_deviation_J=energy(state),
                  switch_work_J=float(.5*start @ (new-old) @ start), windows=[])
    left = 0.
    for right in (.25, 1., 4.):
        h = right-left
        state[-1] = 0.
        propagated = expm(A*h) @ state
        change = float(sensor @ (final-start))
        row = dict(window_us=[left, right], mean_change_rad=change+float(propagated[-1])*1e-6/h,
                   end_delta_K=(propagated[t][:2]*.001).tolist(), end_deviation_J=energy(propagated))
        if thermal_degree > 1:
            row["end_bubbles_K"] = (propagated[t][2:thermal_degree+1]*.001).tolist()
        if check and not left:
            # Absolute SI coordinates and applied loads, no equilibrium shift.
            mass, capacity = cho_factor(M), cho_factor(C)

            def rates(_, y):
                rhs = B @ y[t] - new @ y[x]
                acceleration = cho_solve(mass, rhs) - 1e6*y[v]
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


def compare(degree):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["degree"] = degree
    changed = dict(case, tangent_N_m3=case["tangent_N_m3"][::-1])
    return dict(degree=degree, before_trial_rad=static(case)["trial_rad"],
                after_trial_rad=static(changed)["trial_rad"],
                unchanged=transient(case, swap=False),
                frozen=transient(case, feedback=False, check=degree==3),
                coupled=transient(case, check=degree==3))


if __name__ == "__main__":
    print(json.dumps([compare(p) for p in (3, 4)], indent=2, allow_nan=False))
