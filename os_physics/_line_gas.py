"""Two closed tanks, with a gas bypass from each exposed pickup to the pocket."""
from math import fsum, isfinite

import numpy as np
from scipy.integrate import solve_ivp


def validate(tanks, cmd):
    if cmd["purge"] or list(cmd["head_Pa"]) != [None, None]:
        raise ValueError("closed gas network needs two null heads and no external purge")
    pump = cmd.get("pump_Pa", [0., 0.])
    if len(pump) != 2 or not all(isfinite(h) for h in pump):
        raise ValueError("give two finite pump increments")
    for tank in tanks:
        required = ("gas_Pa", "gas_K", "area_m2", "hydro_Pa_m")
        if any(k in tank for k in ("wall_K", "wall_capacity_J_K", "gas_wall_W_K")):
            required += ("wall_K", "wall_capacity_J_K", "gas_wall_W_K")
        if (not all(0 < tank.get(k, 0) < float("inf") for k in required)
                or not isfinite(tank["base_m"])
                or tank["liquid_m3"] >= tank["capacity_m3"]):
            raise ValueError("check both gas states, tank geometry and optional gas wall")


def stroke(tanks, cmd, v, cap, gas, gamma, resistance, duration, limits, path, *, isolated=False, release=None):
    """One monotone stroke. Integrate work and heat independently of final inventories."""
    wet = [a["wet"] for a in tanks]
    pump = [h if w else 0. for w, h in zip(wet, cmd.get("pump_Pa", [0., 0.]))]
    air = cap - sum(v)
    volumes = [a["capacity_m3"] - a["liquid_m3"] for a in tanks] + [air]
    pressure = [a["gas_Pa"] for a in tanks] + [gas[0]]
    temp = [a["gas_K"] for a in tanks] + [gas[1]]
    u0 = [p*z/(gamma-1) for p, z in zip(pressure, volumes)]
    nr = [p*z/t for p, z, t in zip(pressure, volumes, temp)]
    ua = [a.get("gas_wall_W_K", 0.) for a in tanks]
    wall = [a.get("wall_K", 0.) for a in tanks]
    cw = [a.get("wall_capacity_J_K", 1.) for a in tanks]
    slope = [a["hydro_Pa_m"]/a["area_m2"] if w else 0. for a, w in zip(tanks, wet)]
    gravity = [a["hydro_Pa_m"]*a["base_m"] + k*a["liquid_m3"] if w else 0.
               for a, k, w in zip(tanks, slope, wet)]
    heads = [pressure[i] + gravity[i] + pump[i] for i in range(2)]
    if min(heads) <= 0:
        raise ValueError("nonpositive tank head")
    full = air == 0
    if full and any(wet):
        delta = heads[0] - heads[1]
        # At a reversal use the initial thermal derivative of the drive.
        if abs(delta) < 1e-12*max(heads):
            delta = (ua[0]*(wall[0]-temp[0])/volumes[0]
                     - ua[1]*(wall[1]-temp[1])/volumes[1])
        inlet = int(delta < 0)
        if delta and not wet[inlet]:
            full = False
            v = [0., 0.]
            v[1-inlet] = cap

    # Each connected gas is perfectly mixed. A full line isolates the tanks.
    dry = [i for i in range(2) if not wet[i]] if not full else []
    groups = [[i] for i in range(2) if i not in dry]
    if not full:
        groups.append(dry + [2])

    def state(y):
        z = [volumes[0]+y[0], volumes[1]+y[1], air-y[0]-y[1]]
        p, t = [0.]*3, [1.]*3
        # y[2:5] is compression work, y[5:7] is heat from tank walls.
        for group in groups:
            energy = sum(u0[i]+y[2+i]+(y[5+i] if i<2 else 0.) for i in group)
            size = max(sum(z[i] for i in group), 1e-10*sum(volumes[i] for i in group))
            inventory = sum(nr[i] for i in group)
            for i in group:
                p[i] = (gamma-1)*energy/size
                t[i] = (gamma-1)*energy/inventory
        return z, p, t

    def rhs(_, y):
        _, p, t = state(y)
        h = [p[i]+gravity[i]-slope[i]*y[i]+pump[i] for i in range(2)]
        if full:
            left = (h[0]-h[1])/sum(resistance) if any(wet) and not isolated else 0.
            q = [left, -left]
        else:
            q = [(h[i]-p[2])/resistance[i] if wet[i] else 0. for i in range(2)]
            # A seat at a depleted submerged leg prevents bubbling.
            for i in range(2):
                if v[i] == 0 and y[i] <= 0:
                    q[i] = max(q[i], 0.)
        heat = [ua[i]*(wall[i]-y[5+i]/cw[i]-t[i]) for i in range(2)]
        return [*q, -p[0]*q[0], -p[1]*q[1], p[2]*sum(q), *heat,
                sum(r*x*x for r, x in zip(resistance, q))]

    events = []
    labels = []

    def stop(fn, direction, label):
        fn.direction, fn.terminal = direction, True
        events.append(fn)
        labels.append(label)

    q0 = rhs(0, [0.]*8)
    for i in range(2):
        stop(lambda _, y, i=i: y[i]-limits[i], 1 if wet[i] else -1, "trip")
        if not full and v[i] > 0:
            stop(lambda _, y, i=i: v[i]+y[i], -1, i)
        if abs(q0[i])*resistance[i] > 1e-11*max(heads):
            direction = -1 if q0[i]>0 else 1
            def reversal(s, y, i=i, direction=direction):
                return rhs(s, y)[i]*resistance[i]-direction*1e-12*max(heads)
            stop(reversal, direction, "reverse")
    if release is not None:
        # Wall heat can reopen an empty-line seat or a float valve.
        i, direction = release
        def unseat(_, y):
            _, p, _ = state(y)
            return direction*(p[i]+gravity[i]+pump[i]-p[1-i])-2e-12*max(heads)
        stop(unseat, 1, "unseat")
    if dry:
        stop(lambda _, y: air-y[0]-y[1], -1, "fill")
    # Wall and work states can stay exactly zero. Scale differences by
    # physical volume and energy instead of a nearly vanishing component.
    scales = [cap]*2+[max(heads)*cap]*6
    def jac(s, y):
        base = np.array(rhs(s, y))
        out = np.empty((8, 8))
        for j, scale in enumerate(scales):
            trial = y.copy()
            trial[j] += scale*1e-8
            out[:, j] = (rhs(s, trial)-base)/(scale*1e-8)
        return out

    sol = solve_ivp(rhs, (0, duration), [0.]*8, method="Radau",dense_output=path is not None, events=events, jac=jac,
                    rtol=1e-10, atol=[cap*1e-13]*2+[max(heads)*cap*1e-13]*6)
    if path is not None:
        path.extend([sol.sol,sol.y[:2,0]])
    event = next((k for k, times in zip(labels, sol.t_events) if len(times)), None)
    y = sol.y[:, -1].tolist()
    dv = y[:2]
    end = [cap, 0.] if full or event == "fill" else [v[i]+dv[i] for i in range(2)]
    if event in (0, 1):
        end[event] = 0.
    z, p, t = state(y)
    z[2] = cap-sum(end)
    if (not sol.success or min(end)<0 or min(z[:2])<=0 or z[2]<0
            or (not full and not dry and z[2]<=0) or min(t)<=0):
        raise ValueError("unresolved gas network boundary")
    budgets = []
    for i, a in enumerate(tanks):
        d = dv[i]
        grav = d*(gravity[i]-.5*slope[i]*d)
        a.update(gas_Pa=p[i], gas_K=t[i])
        if ua[i]:
            a["wall_K"] -= y[5+i]/cw[i]
        budgets.append(dict(gas_work_in_J=y[2+i], gravity_out_J=grav,
                            pump_work_J=pump[i]*d, head_work_J=pump[i]*d+grav-y[2+i]))
    stored = [p[i]*z[i]/(gamma-1)-u0[i] for i in range(3)]
    change = [p[i]*z[i]/t[i]-nr[i] for i in range(3)]
    audit = dict(connected_ends=dry, stored_J=stored, wall_in_J=y[5:7],
                 gas_nR_in_J_K=change, inventory_error_J_K=fsum(change),
                 energy_error_J=fsum(stored)-fsum(y[2:7]), event=event)
    mode = "full" if full else "connected" if dry else "sealed"
    return (float(sol.t[-1]), mode, end, dv, (p[2], t[2]), y[7],
            heads, budgets, y[4], audit)
