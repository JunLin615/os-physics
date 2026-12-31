"""Small-signal water hammer and gas ducts with screened free-piston junctions."""
import argparse
import json
from math import ceil, fsum, isfinite

import numpy as np
from scipy.sparse import bmat, coo_matrix, diags
from scipy.sparse.linalg import factorized


def tank_compliance(reservoir, gamma):
    """Equilibrium adiabatic gas volume including dilute, retained bubbles."""
    volume = reservoir["capacity_m3"]-reservoir["liquid_m3"]
    pressure = reservoir["gas_Pa"]
    if not (1 < gamma < np.inf and 0 < volume < np.inf and 0 < pressure < np.inf):
        raise ValueError("check equilibrium pressure, volume and heat capacity ratio")
    return volume/(gamma*pressure)


def _vector(values, n):
    x = np.asarray(values, dtype=float)
    if x.shape != (n,) or not np.isfinite(x).all():
        raise ValueError("give one finite value per junction")
    return x


def history(*, junction_m3_Pa, pipes, commands, max_step_s, initial_Pa=None, jacket=None,
            transport=None, tanks=None, initial_mean_m3_s=None, continuous_mean=None, phases=None,
            cell_carrier=None):
    """Stream each implicit midpoint step. Pressures are perturbations in Pa."""
    n = len(junction_m3_Pa)
    if initial_mean_m3_s is not None:
        if tanks is None:
            raise ValueError("initial mean flow requires tanks")
        initial_mean_m3_s = _vector(initial_mean_m3_s, len(pipes))
    if cell_carrier is not None and (tanks is None or phases is not None
                                     or initial_mean_m3_s is not None or continuous_mean is not None):
        raise ValueError("cell carrier requires tanks without phases or mean drives")
    if phases is not None and tanks is None:
        raise ValueError("phase transport requires tanks")
    if tanks is not None:
        from ._coolant_tanks import Tanks
        tanks = Tanks(tanks, junction_m3_Pa, pipes, transport, jacket, initial_mean_m3_s)
        if cell_carrier is not None:
            if isinstance(cell_carrier, dict):
                if "mobile" not in cell_carrier or set(cell_carrier)-{"mobile", "valves", "cushion_kg"}:
                    raise ValueError("give mobile lines and optional valves and cushion_kg")
                from ._coolant_mobile import Mobile
                tanks.phases = Mobile(tanks, jacket, transport, **cell_carrier)
            else:
                from ._coolant_cells import Cells
                tanks.phases = Cells(tanks, jacket, transport, cell_carrier)
        elif phases is not None:
            from ._coolant_phases import Phases
            tanks.phases = Phases(tanks, jacket, **phases)
        else:
            tanks.check_gas()
        junction_m3_Pa = tanks.compliance()
        pipes = [dict(pipe, mixture=dict(pipe["mixture"], **tanks.reference(i, jacket["initial_K"])))
                 for i, pipe in enumerate(pipes)]
    C = list(_vector(junction_m3_Pa,n))
    p = list(_vector(initial_Pa if initial_Pa is not None else [0.]*n,n))
    if (not n or not pipes or not commands or min(C)<0 or not 0 < max_step_s < np.inf):
        raise ValueError("give nonnegative compliance, connected pipes, commands and positive step")
    start, end, groups = [], [], []
    M, R, q, area, transit = [], [], [], [], []
    for pipe in pipes:
        if set(pipe)-{"ends","cells","length_m","area_m2","density_kg_m3","speed_m_s",
                      "resistance_Pa_s_m3","initial_m3_s","mixture"}:
            raise ValueError("unrecognized pipe parameter")
        i,j = pipe["ends"]
        k = pipe["cells"]
        length, a, rho, c = (pipe[key] for key in
                              ("length_m","area_m2","density_kg_m3","speed_m_s"))
        drag = pipe.get("resistance_Pa_s_m3",0.)
        flow = pipe.get("initial_m3_s",0.)
        if (type(k) != int or k < 1 or any(type(v)!=int or not 0<=v<n for v in (i,j))
                or i==j or not all(0 < x < np.inf for x in (a,rho,c,length))
                or not 0 <= drag < np.inf or not isfinite(flow)):
            raise ValueError("check pipe end indices, cell count, flow and physical constants")
        dx = length/k
        if "mixture" in pipe:
            from .coolant_bubbles import properties
            state = properties(pipe, **pipe["mixture"])
            densities = state["density_kg_m3"]
            capacities = state["compliance_m3_Pa"]
            transit.extend(dx/v for v in state["speed_m_s"])
        else:
            densities = [rho]*k
            capacities = [a*dx/(rho*c*c)]*k
            transit.append(dx/c)
        C[i] += capacities[0]/2
        C[j] += capacities[-1]/2
        nodes = [i,*range(len(C),len(C)+k-1),j]
        C.extend((l+r)/2 for l,r in zip(capacities,capacities[1:]))
        p.extend(np.linspace(p[i],p[j],k+1)[1:-1])
        groups.append((nodes, slice(len(q),len(q)+k)))
        start.extend(nodes[:-1])
        end.extend(nodes[1:])
        q.extend([flow]*k)
        M.extend(density*dx/a for density in densities)
        R.extend([drag/k]*k)
        area.extend([a]*k)
    if min(C)<=0:
        raise ValueError("isolated zero compliance junction")
    C, p, M, R, q, area = map(np.array,(C,p,M,R,q,area))
    count = len(q)
    B = coo_matrix((np.repeat([1.,-1.],count),
                    (start+end, np.tile(np.arange(count),2))), shape=(len(C),count)).tocsc()
    if jacket is not None:
        from ._coolant_jacket import Jacket
        jacket = Jacket(groups, R, **jacket)
    keys = {"duration_s", "injection_m3_s"}
    if transport is not None:
        from ._coolant_transport import Transport
        transport = Transport(pipes, transport, groups, junction_m3_Pa, jacket)
        keys.add("streams")
    carrier = None
    if continuous_mean is not None:
        from ._coolant_spool import Carrier
        if tanks is None:
            raise ValueError("continuous mean requires tanks")
        carrier = Carrier(tanks, **continuous_mean)

    def windows(duration, cmd):
        if carrier is None:
            if jacket is None:
                yield duration, R, None
            else:
                for span, drag in jacket.intervals(duration):
                    yield span, drag, None
            return
        blocks, span = jacket.clock(duration)
        for _ in range(blocks):
            for h, solution in carrier.segments(tanks, cmd["streams"], span):
                for window, drag in jacket.intervals(h):
                    yield window, drag, solution

    time = 0.
    for index,cmd in enumerate(commands):
        if set(cmd) != keys:
            raise ValueError(f"give command keys {sorted(keys)}")
        duration = cmd["duration_s"]
        if not 0 < duration < np.inf:
            raise ValueError("give positive command duration")
        injection = np.pad(_vector(cmd["injection_m3_s"],n),(0,len(C)-n))
        if tanks is not None:
            tanks.ports = None
            if any("ports" in stream for stream in cmd["streams"]):
                from ._coolant_ports import Ports
                streams = [dict(s) for s in cmd["streams"]]
                if len(streams) != len(pipes):
                    raise ValueError("give one tank stream per pipe")
                tanks.ports = Ports(tanks, streams)
                cmd = dict(cmd, streams=streams)
        if transport is not None and tanks is None:
            transport.prepare(cmd["streams"], jacket, duration)
        offset = 0.
        for block, (window, R, solution) in enumerate(windows(duration, cmd)):
            if carrier is None:
                offset = block*window
            if cell_carrier is not None:
                transport.jobs = tanks.phases.prepare(cmd["streams"], jacket)
            elif tanks is not None:
                feeds = tanks.prepare(cmd["streams"], window, jacket, solution)
                if tanks.phases is None:
                    transport.prepare(feeds, jacket, window)
                else:
                    transport.jobs = tanks.phases.prepare(transport.lines, feeds, jacket, window)
            steps = ceil(window/max_step_s)
            dt = window/steps
            # Solve increments. Opposite off-diagonal blocks cancel in the
            # discrete power identity even for dissimilar pipe impedances.
            solve = factorized(bmat([[diags(C/dt),.5*B],[-.5*B.T,diags(M/dt+.5*R)]],
                                    format="csc"))
            for step in range(steps):
                dp,dq = np.split(solve(np.r_[injection-B@q, B.T@p-R*q]),[len(C)])
                pm,qm = p+.5*dp,q+.5*dq
                change = .5*(C@((p+dp)**2-p**2)+M@((q+dq)**2-q**2))
                work = dt*(injection@pm)
                loss = dt*R*qm**2
                force = area*(B.T@pm-R*qm)
                momentum = area*M*dq
                p,q = p+dp,q+dq
                if not (np.isfinite(p).all() and np.isfinite(q).all()):
                    raise ValueError("unresolved wave state")
                row = dict(time_s=time+offset+(step+1)*dt, command=index, duration_s=dt,
                           max_courant=dt/min(transit), junction_Pa=p[:n].tolist(),
                           injected_J=float(work), stored_change_J=float(change),
                           loss_J=float(fsum(loss)), energy_error_J=float(change+fsum(loss)-work),
                           volume_error_m3=float(C@dp-dt*fsum(injection)),
                           pipes=[dict(pressure_Pa=p[nodes].tolist(), flow_m3_s=q[s].tolist(),
                                       loss_J=float(fsum(loss[s])),
                                       momentum_change_N_s=float(fsum(momentum[s])),
                                       impulse_N_s=float(dt*fsum(force[s])),
                                       impulse_error_N_s=float(fsum(momentum[s]-dt*force[s])))
                                  for nodes,s in groups])
                if jacket is not None:
                    row["jacket"] = jacket.collect(loss, work, change, step+1 == steps)
                if transport is not None and step+1 == steps:
                    update = transport.advance(C, M, p, q, transit, tanks, row["jacket"])
                    budget = row["jacket"]
                    budget["transport"] = update
                    budget["total_wave_change_J"] = budget["wave_change_J"] + update["parameter_work_J"]
                    # Return post-exchange states. Step ledgers still describe
                    # the midpoint interval before this instantaneous exchange.
                    update["before_junction_Pa"] = row["junction_Pa"]
                    row["junction_Pa"] = p[:n].tolist()
                    for result, (nodes, s) in zip(row["pipes"], groups):
                        result.update(before_pressure_Pa=result["pressure_Pa"],
                                      before_flow_m3_s=result["flow_m3_s"],
                                      pressure_Pa=p[nodes].tolist(), flow_m3_s=q[s].tolist())
                yield row
            offset += window
        time += duration


def solve(*, junction_m3_Pa, pipes, commands, max_step_s, initial_Pa=None, jacket=None,
          transport=None, tanks=None, initial_mean_m3_s=None, continuous_mean=None, phases=None,
          cell_carrier=None):
    """Collect JSON-compatible acoustic and optional mean-flow histories."""
    return dict(history=list(history(junction_m3_Pa=junction_m3_Pa, pipes=pipes, commands=commands,
                                     max_step_s=max_step_s, initial_Pa=initial_Pa, jacket=jacket,
                                     transport=transport, tanks=tanks, initial_mean_m3_s=initial_mean_m3_s,
                                     continuous_mean=continuous_mean, phases=phases,
                                     cell_carrier=cell_carrier)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=argparse.FileType("r"))
    for row in history(**json.load(parser.parse_args().case)):
        print(json.dumps(row,allow_nan=False))
