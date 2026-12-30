"""Independent dense P1 method of lines for the synthetic moving shoe."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import solve
from .cut_shoe import case


def moments(d, weight=None):
    """Return area-normalized integrals of NN' and NN' d over d>0.

    Optional weight replaces the last d inside the integral only.
    A straight cut either retains a corner triangle or removes one.
    Integrate barycentric monomials by factorial moments.
    """
    eye = np.eye(3)
    mass = (1+eye)/12

    def cubic(values):
        return ((1+eye)*(values.sum()+values[:, None]+values[None, :]))/60

    values = d if weight is None else weight
    positive = d > 0
    count = positive.sum()
    if count == 3:
        return mass, cubic(values)
    if count == 0:
        return 0*mass, 0*mass
    i, j, k = np.argsort(d) if count == 2 else np.argsort(-d)
    r, s = d[i]/(d[i]-d[[j, k]])
    transform = np.array([eye[i], eye[i]+r*(eye[j]-eye[i]), eye[i]+s*(eye[k]-eye[i])])
    A = r*s*(transform.T @ mass @ transform)
    local = np.array([d[i], 0., 0.]) if weight is None else transform @ values
    B = r*s*(transform.T @ cubic(local) @ transform)
    return (A, B) if count == 1 else (mass-A, cubic(values)-B)


def reference(mesh, rtol=1e-10, *, gap_m=3.7e-6, watch=None, sample_s=None, condensed=False,
              baths=((1., 300.),), point_m=None, method="DOP853"):
    # Only coordinates and connectivity are reused. Displacements are
    # component-major. Material is isotropic with zero Poisson ratio.
    schedule = np.asarray(baths, float)
    if (schedule.ndim != 2 or schedule.shape[1] != 2 or not len(schedule)
            or not np.isfinite(schedule).all() or np.any(schedule[:, 1] <= 0)
            or schedule[-1, 0] != 1 or np.any(np.diff(np.r_[0., schedule[:, 0]]) <= 0)):
        raise ValueError("use increasing end times through 1 s with positive bath temperatures")
    x = np.array(mesh["nodes_m"])
    cells = np.array(mesh["tetrahedra"])
    n, m = len(x), len(cells)
    K = np.zeros((3*n, 3*n))
    H = np.zeros((n, n))
    P = np.zeros((m, n))
    G = np.zeros((m, 3*n))
    volume = np.zeros(m)
    faces = []
    E, alpha, spring = 70e9, 2e-5, 5e12
    for i, ids in enumerate(cells):
        xyz = x[ids]
        D = np.column_stack((np.ones(4), xyz))
        v = volume[i] = abs(np.linalg.det(D))/6
        grad = np.linalg.inv(D)[1:]
        H[np.ix_(ids, ids)] += 10*v*(grad.T @ grad)
        P[i, ids] = .25
        G[i, ids] = grad[0]
        # 2 mu epsilon:epsilon, with 2 mu = E.
        for a in range(3):
            for b in range(3):
                row = np.zeros(3*n)
                row[ids+n*a] += grad[b]/2
                row[ids+n*b] += grad[a]/2
                live = np.flatnonzero(row)
                K[np.ix_(live, live)] += E*v*np.outer(row[live], row[live])
        face = ids[xyz[:, 0] == .02]
        if len(face) == 3:
            faces.append((face, abs(np.linalg.det(np.c_[np.ones(3), x[face, 1:]]))/2))
    free = np.tile((x[:, 1] > 0) & (x[:, 1] < .01), 3)
    load = E*alpha*(G.T @ (volume[:, None]*P))
    cap = np.diag(1e6*(P.T @ volume))

    if condensed:
        # Eliminate all free coordinates except the normal motion on the shoe.
        surface = np.flatnonzero(free[:n] & (x[:, 0] == .02))
        inside = np.setdiff1d(np.flatnonzero(free), surface)
        coupling = K[np.ix_(inside, surface)]
        fixed = np.zeros(3*n)
        fixed[:n] = .001*x[:, 1]
        fixed[free] = 0.
        affine = np.column_stack((-K @ fixed, load))
        lift = np.linalg.solve(K[np.ix_(inside, inside)],
                               np.column_stack((affine[inside], -coupling)))
        direct, response = lift[:, :n+1], lift[:, n+1:]
        stiffness = K[np.ix_(surface, surface)]+coupling.T @ response
        drive = affine[surface]-coupling.T @ direct
        base = G[:, inside] @ direct[:, 1:]
        influence = G[:, surface]+G[:, inside] @ response

    def evaluate(theta, bath_K=300.):
        u = np.zeros(3*n)
        u[:n] = .001*x[:, 1]
        for _ in range(15):
            C, B = np.zeros_like(H), np.zeros_like(H)
            d = u[:n]-gap_m
            for ids, area in faces:
                a, b = moments(d[ids])
                C[np.ix_(ids, ids)] += area*spring*a
                B[np.ix_(ids, ids)] += area*spring*.0004*b
            if condensed:
                residual = stiffness @ u[surface]-drive @ np.r_[1., theta]+C[surface] @ d
                reduced = stiffness+C[np.ix_(surface, surface)]
                if np.linalg.norm(residual) < 1e-9:
                    break
                u[surface] -= np.linalg.solve(reduced, residual)
                continue
            residual = K @ u-load @ theta
            residual[:n] += C @ d
            tangent = K.copy()
            tangent[:n, :n] += C
            reduced = tangent[np.ix_(free, free)]
            if np.linalg.norm(residual[free]) < 1e-9:
                break
            u[free] -= np.linalg.solve(reduced, residual[free])
        else:
            raise RuntimeError("independent equilibrium unresolved")
        # Implicit differentiation of mechanical equilibrium.
        if condensed:
            derivative = base+influence @ np.linalg.solve(reduced, drive[:, 1:])
        else:
            derivative = G[:, free] @ np.linalg.solve(reduced, load[free])
        stress = E*(derivative-alpha*P)
        effective = cap+P.T @ ((alpha*volume*(300+P @ theta))[:, None]*stress)
        flow = B @ (theta-(bath_K-300.))
        rate = np.linalg.solve(effective, -H @ theta-flow)
        return np.r_[rate, flow.sum()], (C @ d).sum(), d

    if point_m is not None:
        point = np.asarray(point_m, float)
        if (watch is not None or point.shape != (3,) or not np.isfinite(point).all()
                or point[0] != .02):
            raise ValueError("choose one node or one point on the shoe")
        for vertices, _ in faces:
            weights = np.linalg.solve(np.column_stack((np.ones(3), x[vertices, 1:])).T,
                                      np.r_[1., point[1:]])
            if weights.min() >= -1e-12:
                weights = weights.clip(min=0.)
                weights /= weights.sum()
                break
        else:
            raise ValueError("point outside the shoe")
        watch = vertices

    def event(t, y):
        values = evaluate(y[:-1])[2][watch]
        return values if point_m is None else weights @ values

    state = np.r_[np.full(n, 10.), 0.]
    start, count = 0., 0
    spans, switches = [], []
    for end, bath in schedule:
        ode = solve_ivp(lambda t, y: evaluate(y[:-1], bath)[0], (start, end), state,
                        method=method, dense_output=sample_s is not None,
                        events=event if watch is not None else None, rtol=rtol, atol=rtol*.01)
        if not ode.success:
            raise RuntimeError(ode.message)
        if watch is not None:
            switches.extend(ode.t_events[0].tolist())
        count += ode.nfev
        spans.append(ode.sol)
        state = ode.y[:, -1]
        start = end
    theta = state[:-1]
    extra = {}
    if watch is not None:
        ids = np.flatnonzero(x[:, 0] == .02)
        extra = dict(switch_s=sorted(set(switches)), nodes=ids.tolist(),
                     signed_pressure_Pa=(spring*evaluate(theta)[2][ids]).tolist())
    if point_m is not None:
        extra.update(point_m=point.tolist(), vertices=vertices.tolist(), weights=weights.tolist())
    if sample_s is not None:
        times = np.asarray(sample_s, float)
        if times.ndim != 1 or not len(times) or not np.all((times >= 0) & (times <= 1)):
            raise ValueError("sample within the one second coupon history")
        ids = np.flatnonzero(x[:, 0] == .02)
        samples = []
        for t in times:
            y = spans[np.searchsorted(schedule[:, 0], t)](t)
            _, force, d = evaluate(y[:-1])
            samples.append(dict(time_s=float(t), temperature_K=(300+y[:-1]).tolist(),
                                compression_N=float(force), heat_J=float(y[-1]),
                                nodes=ids.tolist(), signed_pressure_Pa=(spring*d[ids]).tolist()))
        extra["samples"] = samples
    return dict(**extra, heat_J=float(state[-1]), compression_N=float(evaluate(theta)[1]),
                temperature_K=(theta+300).tolist(), evaluations=count)


def compare(width=2, counts=(2, 4, 8, 16)):
    rows = []
    for steps in counts:
        result = solve(case(width, steps))
        if not rows:
            ref = reference(result["case"]["structure"])
        fields = result["fields"]
        feedback = [r["stop_feedback"] for r in fields["intervals"]]
        rows.append(dict(steps=steps, heat_error_J=sum(r["heat_J"] for r in feedback)-ref["heat_J"],
                         compression_error_N=feedback[-1]["compression_N"]-ref["compression_N"],
                         max_error_K=float(np.max(abs(np.subtract(fields["temperature_K"],
                                                                   ref["temperature_K"]))))))
    return dict(width=width, reference=ref, errors=rows)


if __name__ == "__main__":
    for width in (2, 4):
        print(json.dumps(compare(width)))
