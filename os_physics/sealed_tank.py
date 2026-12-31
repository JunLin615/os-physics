"""Lumped sealed receiver with a compressible headspace and reversible liquid lines."""
import numpy as np
from scipy.optimize import brentq


def solve(times_s, *, area_m2, roof_m, level_m, density_kg_m3, capacity_J_m3K,
          gravity_m_s2, liquid_K, gas_K, gas_Pa, gamma, wall_K, wall_J_K,
          lines, source, gas_liquid_W_K=0., gas_wall_W_K=0., liquid_wall_W_K=0.,
          bath_W_K=0., bath_K=300., wall_power_W=0.):
    """Advance an ideal gas, stirred incompressible liquid and wall at absolute pressures."""
    return _march(**locals())


def _march(times_s, *, coupled=None, area_m2, roof_m, level_m, density_kg_m3, capacity_J_m3K,
          gravity_m_s2, liquid_K, gas_K, gas_Pa, gamma, wall_K, wall_J_K,
          lines, source, gas_liquid_W_K=0., gas_wall_W_K=0., liquid_wall_W_K=0.,
          bath_W_K=0., bath_K=300., wall_power_W=0.):
    def positive(*args):
        if any(type(v) not in (int, float) or not np.isfinite(v) or v <= 0 for v in args):
            raise ValueError("use positive finite physical parameters")

    def nonnegative(*args):
        for v in args:
            if type(v) not in (int, float) or not np.isfinite(v) or v < 0:
                raise ValueError("use nonnegative finite coefficients")

    positive(area_m2, roof_m, level_m, density_kg_m3, capacity_J_m3K, gravity_m_s2,
             liquid_K, gas_K, gas_Pa, gamma, wall_K, wall_J_K)
    nonnegative(gas_liquid_W_K, gas_wall_W_K, liquid_wall_W_K, bath_W_K)
    if level_m >= roof_m or not 1 < gamma <= 5/3:
        raise ValueError("leave gas below the roof and give 1 < gamma <= 5/3")
    times = np.asarray(times_s, float)
    if (times.ndim != 1 or len(times) < 2 or times[0] != 0 or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0) or not isinstance(source, str) or not source.strip()):
        raise ValueError("give a source and increasing times_s from zero")

    def schedule(value, signed=False):
        data = np.asarray(value, float)
        if data.ndim == 0:
            data = np.full(len(times)-1, data)
        if (data.shape != (len(times)-1,) or not np.isfinite(data).all()
                or not signed and np.any(data <= 0)):
            raise ValueError("give finite values per interval, positive for K and absolute Pa")
        return data

    def line(pressure_Pa, temperature_K, resistance_Pa_s_m3, quadratic_Pa_s2_m6=0.,
             inertance_Pa_s2_m3=0., initial_flow_m3_s=0.):
        positive(resistance_Pa_s_m3)
        nonnegative(quadratic_Pa_s2_m6, inertance_Pa_s2_m3)
        if not np.isfinite(initial_flow_m3_s):
            raise ValueError("give finite initial_flow_m3_s")
        return (schedule(pressure_Pa), schedule(temperature_K), resistance_Pa_s_m3,
                quadratic_Pa_s2_m6, inertance_Pa_s2_m3, initial_flow_m3_s)

    if not isinstance(lines, list):
        raise ValueError("give a list of liquid lines")
    if lines:
        p, inlet, resistance, drag, inertia, previous = map(
            np.asarray, zip(*(line(**item) for item in lines)))
    else:
        p = inlet = np.empty((0, len(times)-1))
        resistance = drag = inertia = previous = np.empty(0)
    bath, power = schedule(bath_K), schedule(wall_power_W, signed=True)
    total, volume = roof_m*area_m2, level_m*area_m2
    gas_constant = gas_Pa*(total-volume)/gas_K  # nR, J/K
    gas_capacity = gas_constant/(gamma-1)
    hydro = density_kg_m3*gravity_m_s2/area_m2
    a, b, c = gas_liquid_W_K, gas_wall_W_K, liquid_wall_W_K
    matrix = np.array([[a+b, -a, -b], [-a, a+c, -c], [-b, -c, b+c+bath_W_K]])
    temp = np.array([gas_K, liquid_K, wall_K], float)
    steps = []
    for index, dt in enumerate(np.diff(times)):
        linear = resistance+inertia/dt
        driving = p[:, index]+inertia*previous/dt

        def evaluate(bottom, supply, report):
            head = driving-bottom
            q = 2*head/(linear+np.sqrt(linear**2+4*drag*abs(head)))
            feed = inlet[:, index]
            if coupled:
                q, feed, fields = coupled(bottom, supply)
            delta = dt*q.sum()
            v = volume+delta
            # Extend the pressure residual with its limiting signs solely
            # for bracketing. A dry or overfilled root is never accepted.
            if not 0 < v < total:
                if report:
                    raise ValueError("tank reaches empty or full, refine the step or change the model")
                return (-np.inf if v >= total else np.inf), None
            incoming = np.maximum(q, 0)*dt
            outgoing = -np.minimum(q, 0).sum()*dt
            # Exact adiabatic volume work first, then implicit thermal
            # exchange at the new fixed volume. Liquid uses upwind storage.
            work = gas_capacity*temp[0]*np.expm1((gamma-1)*np.log((total-volume)/(total-v)))
            capacities = np.array([gas_capacity, capacity_J_m3K*(volume+incoming.sum()), wall_J_K])
            energy = np.array([work, capacity_J_m3K*(incoming @ (feed-temp[1])),
                               dt*(power[index]+bath_W_K*bath[index])])
            change = np.linalg.solve(np.diag(capacities)+dt*matrix, energy-dt*(matrix@temp))
            end = temp+change
            pressure = gas_constant*end[0]/(total-v)
            error = bottom-pressure-hydro*v
            if not report and not coupled:
                return error, None
            if not np.isfinite(end).all() or min(end) <= 0 or not np.isfinite(error):
                raise ValueError("nonphysical sealed tank state")
            advected = capacity_J_m3K*(incoming @ feed-outgoing*end[1])
            external = dt*(power[index]+bath_W_K*(bath[index]-end[2]))
            storage = [gas_capacity*change[0], capacity_J_m3K*(volume*change[1]+delta*end[1]),
                       wall_J_K*change[2]]
            row = dict(
                time_s=times[index+1], flow_m3_s=q.tolist(), level_m=v/area_m2,
                headspace_m3=total-v, bottom_Pa=bottom, gas_Pa=pressure,
                gas_K=end[0], liquid_K=end[1], wall_K=end[2], pressure_error_Pa=error,
                gas_to_liquid_J=dt*a*(end[0]-end[1]), gas_to_wall_J=dt*b*(end[0]-end[2]),
                liquid_to_wall_J=dt*c*(end[1]-end[2]), gas_work_in_J=work,
                advected_J=advected, external_J=external,
                gas_stored_J=storage[0], liquid_stored_J=storage[1], wall_stored_J=storage[2],
                imbalance_J=sum(storage)-work-advected-external)

            return error, (q, v, end, row, fields if coupled else None)

        def trial(bottom, report=False):
            supply = temp[1]
            for iteration in range(1, (coupled.limit if coupled else 1)+1):
                error, result = evaluate(bottom, supply, report)
                if not coupled or result is None:
                    return result if report else error
                mismatch = result[2][1]-supply
                if abs(mismatch) <= coupled.tolerance:
                    result[3].update(iterations=iteration, supply_error_K=mismatch,
                                     supply_K=supply)
                    return result if report else error
                supply += coupled.relaxation*mismatch
            raise ValueError("sealed liquid temperature unresolved")

        upper = max(gas_Pa+hydro*volume, max(driving, default=0.))
        while trial(upper) < 0:
            upper *= 2
            if not np.isfinite(upper):
                raise ValueError("unable to bracket sealed tank pressure")
        if trial(0.) > 0:
            raise ValueError("liquid depleted or state invalid, refine the step")
        bottom = brentq(trial, 0., upper)
        previous, volume, temp, row, fields = trial(bottom, True)
        if abs(row["pressure_error_Pa"]) > 1e-9*bottom:
            raise ValueError("sealed pressure unresolved or liquid depleted, refine the step")
        if coupled:
            return row, fields
        steps.append(row)
    return dict(source=source, gas_capacity_J_K=gas_capacity, steps=steps)


def example():
    """A synthetic jacket return under opposing external heads."""
    return dict(times_s=[0, 1, 2, 4], area_m2=.01, roof_m=.2, level_m=.1,
                density_kg_m3=1000, capacity_J_m3K=4e6, gravity_m_s2=10,
                liquid_K=300, gas_K=300, gas_Pa=100000, gamma=1.4, wall_K=301,
                wall_J_K=100, gas_liquid_W_K=.1, gas_wall_W_K=.2,
                liquid_wall_W_K=1., bath_W_K=2., bath_K=295., wall_power_W=[10, 0, 0],
                lines=[dict(pressure_Pa=[120000, 90000, 101000], temperature_K=305,
                            resistance_Pa_s_m3=1e8, inertance_Pa_s2_m3=1e7)],
                source="synthetic")


def _network_step(advance, trial, power, offset, circuit, tank, previous, time_s):
    """One sealed bottom manifold. Retry every branch from the same accepted state."""
    spec = dict(tank)
    name = spec.pop("port")
    ports = circuit["ports"]
    branches = circuit["branches"]
    if name in ports or any("temperature_K" in p and p["pressure_Pa"] <= 0
                            for p in ports.values()):
        raise ValueError("use a separate sealed port and positive absolute reservoir pressures")
    ids = [i for i, b in enumerate(branches) if name in (b["a"], b["b"])]
    if not ids:
        raise ValueError("connect at least one branch to the sealed port")
    if previous:
        for key in ("level_m", "gas_Pa", "gas_K", "wall_K", "liquid_K"):
            spec[key] = float(previous[key])

    def coupled(pressure, supply):
        boundary = dict(pressure_Pa=float(pressure), temperature_K=float(supply))
        args = dict(circuit, ports={**ports, name: boundary})
        heat, fluid = advance(trial, power, offset, **args)
        q, feed = [], []
        for i in ids:
            branch = branches[i]
            at_b = branch["b"] == name
            q.append(fluid["network"]["flow_m3_s"][i][0]*(1 if at_b else -1))
            feed.append(heat["temperature_K"][branch["nodes"][-1 if at_b else 0]])
        return np.array(q), np.array(feed), (heat, fluid)

    coupled.limit = circuit.get("max_iterations", 50)
    coupled.tolerance = circuit["tolerance_K"]
    coupled.relaxation = circuit.get("relaxation", 1.)
    cv = circuit["heat_capacity_J_m3K"]
    row, (heat, fluid) = _march(trial["times_s"], source=circuit["source"], lines=[],
                                capacity_J_m3K=cv, coupled=coupled, **spec)
    discharge = -sum(min(0., q) for q in row["flow_m3_s"])
    row.update(time_s=float(time_s), branch_indices=ids,
               supply_error_J=cv*discharge*trial["times_s"][1]*row["supply_error_K"])
    fluid["sealed"] = row
    return heat, fluid
