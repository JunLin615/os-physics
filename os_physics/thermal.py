"""Small lumped thermal networks. SI units, heat positive into nodes."""
import numpy as np

SIGMA = 5.670374419e-8  # Stefan-Boltzmann constant, W/(m² K⁴)


def _vector(values, n, name):
    a = np.asarray(values, dtype=float)
    if a.shape != (n,) or not n or not np.isfinite(a).all():
        raise ValueError(f"{name} requires {n} finite values, one per node")
    return a


def solve(*, power_W, links=(), fixed_K=None, convection=(), radiation=(),
          times_s=None, initial_K=None, capacity_J_K=None):
    """Solve a steady network or take backward Euler steps at the given times."""
    n = len(power_W)
    power = _vector(power_W, n, "power_W")

    def node(i):
        if type(i) is not int or not 0 <= i < n:
            raise ValueError(f"Expected integer node in [0,{n}), got {i!r}")
        return i

    fixed = np.zeros(n, dtype=bool)
    temp = np.full(n, 300.)
    for i, value in (fixed_K or {}).items():
        if isinstance(i, str) and i.isdecimal():
            i = int(i)
        if fixed[node(i)] or not np.isfinite(value) or value <= 0:
            raise ValueError("fixed_K requires unique nodes and positive kelvin")
        fixed[i], temp[i] = True, value
    free = ~fixed

    h = np.zeros(n)
    rad = np.zeros(n)
    ambient = np.zeros(n)
    anchors = set(np.flatnonzero(fixed))
    ambient_K = list(temp[fixed])
    for i, ha, air in convection:
        if not np.isfinite([ha, air]).all() or min(ha, air) <= 0:
            raise ValueError("convection requires positive hA and air temperature")
        h[node(i)] += ha
        ambient[i] += ha * air
        anchors.add(i)
        ambient_K.append(air)
    for i, eps, area, sky in radiation:
        if not np.isfinite([eps, area, sky]).all() or not 0 < eps <= 1 or min(area, sky) <= 0:
            raise ValueError("radiation requires 0 < emissivity <= 1 and positive area and K")
        rad[node(i)] += eps * area * SIGMA
        ambient[i] += eps * area * SIGMA * float(sky)**4
        anchors.add(i)
        ambient_K.append(sky)

    edges = []
    neighbors = [set() for _ in range(n)]
    for i, j, g, *extra in links:
        # Optional affine conductance G(Tmean) = Gref + slope*(Tmean-Tref).
        slope, ref = extra or (0., 300.)
        if (node(i) == node(j) or not np.isfinite([g, slope, ref]).all()
                or min(g, ref) <= 0):
            raise ValueError("links require distinct nodes, positive conductance and reference K")
        edges.append((i, j, g, slope, ref))
        neighbors[i].add(j)
        neighbors[j].add(i)

    transient = times_s is not None
    if transient:
        times = _vector(times_s, len(times_s), "times_s")
        if len(times) < 2 or times[0] != 0 or np.any(np.diff(times) <= 0):
            raise ValueError("times_s must start at zero and increase strictly")
        cap = _vector(capacity_J_K, n, "capacity_J_K")
        initial = _vector(initial_K, n, "initial_K")
        if np.any(cap < 0) or np.any(cap[free] == 0):
            raise ValueError("capacity_J_K must be positive at every free node and nonnegative elsewhere")
        if np.any(initial <= 0) or np.any(initial[fixed] != temp[fixed]):
            raise ValueError("initial_K must be positive and match fixed_K")
        temp[:] = initial
        history = [temp.tolist()]
        steps = np.diff(times)
    else:
        if capacity_J_K is not None or initial_K is not None:
            raise ValueError("supply times_s for a transient solve")
        stack = list(anchors)
        while stack:
            new = neighbors[stack.pop()] - anchors
            stack.extend(new)
            anchors.update(new)
        if len(anchors) < n:
            raise ValueError(f"add fixed_K or cooling to unanchored nodes {sorted(set(range(n))-anchors)}")
        temp[free] = np.mean(ambient_K)
        cap = np.zeros(n)
        steps = [1.]

    def evaluate(t, previous, storage):
        loss = h * t + rad * t**4 - ambient
        residual = loss + storage * (t - previous) - power
        jac = np.diag(h + 4 * rad * t**3 + storage)
        flows = []
        for i, j, g, slope, ref in edges:
            conductance = g + slope * ((t[i] + t[j]) / 2 - ref)
            if conductance <= 0:
                raise ValueError("nonpositive conductance, check material temperature range")
            delta = t[i] - t[j]
            q = conductance * delta
            flows.append(float(q))
            residual[i] += q
            residual[j] -= q
            derivative = slope * delta / 2
            jac[i, i] += conductance + derivative
            jac[j, i] -= conductance + derivative
            jac[i, j] += derivative - conductance
            jac[j, j] -= derivative - conductance
        return residual, jac, loss, flows

    counts = []
    peak = 0.
    for dt in steps:
        previous = temp.copy()
        storage = cap / dt
        for iteration in range(60):
            residual, jac, loss, flows = evaluate(temp, previous, storage)
            error = float(np.max(np.abs(residual[free]), initial=0.))
            if error <= 1e-10 + 1e-10 * np.max(np.abs(power[free]), initial=0.):
                break
            try:
                change = np.linalg.solve(jac[free][:, free], -residual[free])
            except np.linalg.LinAlgError as exc:
                raise ValueError("singular thermal system, check links and sinks") from exc
            temp[free] += change
            if not np.isfinite(temp).all() or np.any(temp <= 0):
                raise ValueError("invalid temperature during iteration, check loads and material data")
        else:
            raise ValueError("thermal balance did not converge, check scaling and loads")
        peak = max(peak, error)
        counts.append(iteration)
        if transient:
            history.append(temp.tolist())

    result = dict(temperature_K=temp.tolist(), link_W=flows,
                  sink_W=np.where(fixed, -residual, 0.).tolist(),
                  environment_W=loss.tolist(), residual_W=peak, iterations=counts)
    if transient:
        result.update(times_s=times.tolist(), history_K=history)
    return result
