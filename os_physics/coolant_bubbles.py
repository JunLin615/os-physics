"""Dilute gas in a full cooling pipe with distributed separation and acoustic readback."""
import argparse
import json
from math import ceil, fsum

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply


def _volume(pipe):
    n = pipe["cells"]
    if (type(n) is not int or n < 1 or not all(0 < pipe[k] < np.inf for k in
            ("area_m2", "length_m", "speed_m_s", "density_kg_m3"))):
        raise ValueError("give positive pure liquid properties, dimensions and cells")
    return pipe["area_m2"] * (pipe["length_m"]/n)


def _mass(values, n):
    m = np.array(values, dtype=float)
    if m.shape != (n, 2) or not np.isfinite(m).all() or np.min(m) < 0:
        raise ValueError("give finite nonnegative fine and coarse masses per cell")
    return m


def properties(pipe, *, cell_kg, pressure_Pa, gas_K, gas_R_J_kgK, gamma):
    """Frozen homogeneous mixture. Pressure is absolute. No bubble resonance."""
    volume = _volume(pipe)
    m = _mass(cell_kg, pipe["cells"])
    gas_K = np.asarray(gas_K, float)
    pressure_Pa = np.asarray(pressure_Pa, float)
    if not (pressure_Pa.shape in ((), (len(m),))
            and np.all((0 < pressure_Pa) & np.isfinite(pressure_Pa))
            and gas_K.shape in ((), (len(m),))
            and np.all((0 < gas_K) & np.isfinite(gas_K))
            and 0 < gas_R_J_kgK < np.inf and 1 < gamma < np.inf):
        raise ValueError("invalid gas reference state")
    rho = pipe["density_kg_m3"]
    gas_density = pressure_Pa / (gas_R_J_kgK*gas_K)
    alpha = m.sum(axis=1)/(volume*gas_density)
    if not np.all(alpha < 1):
        raise ValueError("gas exhausts liquid cell volume")
    density = (1-alpha)*rho + alpha*gas_density
    beta = (1-alpha)/(rho*pipe["speed_m_s"]**2) + alpha/(gamma*pressure_Pa)
    return dict(void_fraction=alpha.tolist(), density_kg_m3=density.tolist(),
                compliance_m3_Pa=(volume*beta).tolist(),
                speed_m_s=(1/np.sqrt(density*beta)).tolist())


def pickup(steps, tank, penetration):
    """Replay a fraction of the screened mass as feed to an independent test line."""
    if not (type(tank) is int and tank >= 0 and 0 <= penetration <= 1):
        raise ValueError("give tank index and gas penetration in [0,1]")
    held = 0.
    for row in steps:
        g = row["gas_network"]
        matches = [b for b in g["bubbles"] if b["tank"] == tank]
        if len(matches) != 1:
            raise ValueError("need a screened suspension for this tank")
        dt = row["duration_s"]
        volume = g["lane_withdrawal_m3"][tank]
        captured = penetration*matches[0]["screen_kg"]
        if not (0 < dt < np.inf and 0 <= volume < np.inf and 0 <= captured < np.inf):
            raise ValueError("unresolved withdrawal or screen capture")
        held += captured
        sent = held if volume else 0.
        held -= sent
        yield dict(duration_s=dt, flow_m3_s=volume/dt, inlet_kg=[sent, 0.],
                   pickup_held_kg=held)


def _advect(n, turnover):
    # State rows: constant inlet mass per substep, stirred cells, outlet meter.
    # Generator integrated over one substep. Both classes use the same operator.
    rates = np.broadcast_to(turnover, (n,))
    return diags([[0., *(-rates), 0.], [1., *rates]],
                 [0, -1], format="csr")


def history(*, pipe, commands, max_step_s, collision_m3_kg_s, separation_s_inv,
            pressure_Pa, gas_K, gas_R_J_kgK, gamma, initial_kg=None, exchange=None):
    """One record per prescribed stroke. Flow may reverse between strokes."""
    volume = _volume(pipe)
    n = pipe["cells"]
    if "mixture" in pipe:
        raise ValueError("supply the pure carrier pipe and use initial_kg to restart")
    rates = np.asarray(separation_s_inv, dtype=float)
    if (not 0 < max_step_s < np.inf or not 0 <= collision_m3_kg_s < np.inf
            or rates.shape != (2,) or not np.all((0 <= rates) & (rates < np.inf))):
        raise ValueError("check step, collision coefficient and both separation rates")
    m = np.zeros((n, 2)) if initial_kg is None else _mass(initial_kg, n)
    gas = dict(pressure_Pa=pressure_Pa, gas_K=gas_K, gas_R_J_kgK=gas_R_J_kgK, gamma=gamma)
    if np.ndim(gas_K):
        raise ValueError("use a scalar reference gas temperature and optional exchange class_K")
    if exchange is not None:
        from ._coolant_exchange import Exchange
        properties(pipe, cell_kg=np.zeros_like(m), **gas)
        exchange = Exchange(pipe, volume, m, gas, **exchange)
    else:
        properties(pipe, cell_kg=m, **gas)
    limit = volume*pressure_Pa/(gas_R_J_kgK*gas_K)
    time = 0.
    for cmd in commands:
        keys = set(cmd)-{"pickup_held_kg"}
        if exchange is not None:
            if "inlet_K" not in keys:
                raise ValueError("thermal exchange requires inlet_K")
            keys -= {"inlet_K", "inlet_class_K"}
        if keys != {"duration_s", "flow_m3_s", "inlet_kg"}:
            raise ValueError("give duration_s, signed flow_m3_s and two inlet masses")
        held = cmd.get("pickup_held_kg", 0.)
        if not 0 <= held < np.inf:
            raise ValueError("invalid mass at pickup")
        duration, q = cmd["duration_s"], cmd["flow_m3_s"]
        feed = _mass([cmd["inlet_kg"]], 1)[0]
        if not (0 < duration < np.inf and np.isfinite(q)) or (q == 0 and feed.any()):
            raise ValueError("check stroke duration and carrier flow for gas feed")
        if exchange is not None:
            exchange.start(cmd, feed, abs(q)*duration/volume)
        elif feed.sum() >= abs(q)*duration*limit/volume and feed.any():
            raise ValueError("gas exhausts incoming stream")
        count = ceil(duration/max_step_s)
        dt = duration/count
        loss = -np.expm1(-rates*dt/4)
        order = slice(None, None, -1 if q < 0 else 1)
        rates_cell = abs(q)*dt/volume
        if exchange is not None:
            rates_cell *= exchange.full/exchange.capacity[order]
        operator = _advect(n, rates_cell)
        outlet = np.zeros(2)
        separated = np.zeros_like(m)
        merged = np.zeros(n)
        before = m.sum(axis=0)
        for _ in range(count):
            if exchange is not None:
                exchange.relax(m, dt/2)
            # Symmetric separation, binary merger, advection, merger, separation.
            for half in range(2):
                if half and q:
                    y = expm_multiply(operator, np.vstack((feed/count, m[order], outlet)))
                    m[order] = y[1:-1]
                    outlet = y[-1]
                    if exchange is not None:
                        exchange.advect(operator, order, count)
                for split in range(2):
                    if split:
                        ratio = collision_m3_kg_s*(dt/2)*m[:, 0]/volume
                        transfer = m[:, 0]*(ratio/(1+ratio))
                        m[:, 0] -= transfer
                        m[:, 1] += transfer
                        merged += transfer
                        if exchange is not None:
                            exchange.merge(ratio/(1+ratio))
                    if exchange is not None:
                        exchange.remove(loss)
                    removed = m*loss
                    m -= removed
                    separated += removed
            if exchange is not None:
                exchange.relax(m, dt/2)
        time += duration
        mixture = dict(gas, cell_kg=m.tolist())
        extra = {}
        if exchange is not None:
            mixture["gas_K"], extra["exchange"] = exchange.report(m)
        delta = m.sum(axis=0)-before + outlet+separated.sum(axis=0)-feed
        converted = fsum(merged)
        yield dict(time_s=time, pickup_held_kg=held, substeps=count, inlet_kg=feed.tolist(),
                   outlet_end=0 if q < 0 else 1, outlet_kg=outlet.tolist(),
                   separated_kg=separated.tolist(), coalesced_kg=merged.tolist(),
                   mass_error_kg=fsum(delta),
                   class_error_kg=(delta+[converted,-converted]).tolist(),
                   mixture=mixture, **extra, **properties(pipe, **mixture))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=argparse.FileType("r"))
    for row in history(**json.load(parser.parse_args().case)):
        print(json.dumps(row, allow_nan=False))
