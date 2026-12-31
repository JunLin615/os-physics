"""Slow through-flow on the acoustic mesh with conservative coefficient jumps."""
from itertools import chain

import numpy as np

from . import coolant_bubbles


def _strokes(blocks, dt, flow, mass):
    for _ in range(blocks):
        yield dict(duration_s=dt, flow_m3_s=flow, inlet_kg=(mass/blocks).tolist())


class Transport:
    def __init__(self, pipes, transport, groups, junction, jacket):
        if jacket is None or len(transport) != len(pipes):
            raise ValueError("transport requires a jacket and one entry per pipe")
        self.junction = junction
        self.groups = groups
        self.lines = []
        for pipe, spec, (_, span) in zip(pipes, transport, groups):
            bare = pipe.copy()
            mixture = bare.pop("mixture", None)
            ids = jacket.ids[span].tolist()
            if spec is not None:
                if (mixture is None or len(set(ids)) != len(ids)
                        or set(spec) != {"cp_J_kgK", "collision_m3_kg_s",
                                         "separation_s_inv", "max_step_s", "source"}
                        or not 0 < spec["cp_J_kgK"] < np.inf):
                    raise ValueError("check mixture, distinct reach nodes and transport data")
            self.lines.append((bare, spec, mixture, ids))

    def prepare(self, streams, jacket, duration):
        if len(streams) != len(self.lines):
            raise ValueError("give one mean stream per pipe")
        self.jobs = []
        thermal = []
        for (pipe, spec, mixture, ids), stream in zip(self.lines, streams):
            if spec is None:
                if stream is not None:
                    raise ValueError("give null for a stationary pipe")
                self.jobs.append(None)
                continue
            if not stream or set(stream) != {"flow_m3_s", "inlet_K", "inlet_kg"}:
                raise ValueError("give signed mean flow, inlet temperature and gas masses")
            q = stream["flow_m3_s"]
            rate = abs(q)*pipe["density_kg_m3"]*spec["cp_J_kgK"]
            thermal.append(dict(nodes=ids if q >= 0 else ids[::-1], capacity_rate_W_K=rate,
                                inlet_K=stream["inlet_K"], source=spec["source"]))
            gas = {k:v for k,v in mixture.items() if k != "cell_kg"}
            options = {k:v for k,v in spec.items() if k not in ("cp_J_kgK", "source")}
            feed = np.asarray(stream["inlet_kg"], float)
            if feed.shape != (2,):
                raise ValueError("give two gas masses per stroke")
            blocks, dt = jacket.clock(duration)
            job = coolant_bubbles.history(
                pipe=pipe, initial_kg=mixture["cell_kg"], **gas, **options,
                commands=_strokes(blocks, dt, q, feed))
            self.jobs.append(chain([next(job)], job))
        jacket.network["coolant_streams"] = thermal

    def advance(self, C, M, p, q, transit, tanks, budget):
        # Rebuild the shared nodal capacity before changing any junction pressure.
        records = [None if job is None else next(job) for job in self.jobs]
        if tanks is not None:
            if tanks.phases is None:
                budget["tanks"] = tanks.collect(records, budget["thermal"]["coolant_J"])
            else:
                tanks.phases.collect(records, budget)
            self.junction = tanks.compliance()
            for i, state in enumerate(records):
                state["mixture"].update(tanks.reference(i, budget["temperature_K"]))
                state.update(coolant_bubbles.properties(self.lines[i][0], **state["mixture"]))
        new_C = np.zeros_like(C)
        new_C[:len(self.junction)] = self.junction
        new_M = np.empty_like(M)
        transit.clear()
        for i, (state, line, group) in enumerate(zip(records, self.lines, self.groups)):
            pipe, spec, mixture, ids = line
            nodes, span = group
            dx = pipe["length_m"]/pipe["cells"]
            area = pipe["area_m2"]
            if state is not None:
                self.lines[i] = (pipe, spec, state["mixture"], ids)
            if state is None and mixture is not None:
                state = coolant_bubbles.properties(pipe, **mixture)
            if state is None:
                rho, c = pipe["density_kg_m3"], pipe["speed_m_s"]
                half = np.full(pipe["cells"], .5*area*dx/(rho*c*c))
                transit.append(dx/c)
            else:
                half = .5*np.asarray(state["compliance_m3_Pa"])
                rho = np.asarray(state["density_kg_m3"])
                transit.extend(dx/v for v in state["speed_m_s"])
            new_C[nodes[:-1]] += half
            new_C[nodes[1:]] += half
            new_M[span] = rho*dx/area
        # At fixed excess volume and momentum the parameter drive supplies
        # the difference of the quadratic energies. It is not drag heating.
        pp = p*(C/new_C)
        qq = q*(M/new_M)
        pressure = float(.5*(C*p)@(pp-p))
        kinetic = float(.5*(M*q)@(qq-q))
        if not np.isfinite([pressure, kinetic]).all():
            raise ValueError("unresolved transport update")
        audit = dict(lines=records, pressure_work_J=pressure, kinetic_work_J=kinetic,
                     parameter_work_J=pressure+kinetic,
                     max_volume_error_m3=float(np.max(np.abs(new_C*pp-C*p))),
                     max_inertance_flow_error_Pa_s=float(np.max(np.abs(new_M*qq-M*q))))
        C[:], M[:], p[:], q[:] = new_C, new_M, pp, qq
        return audit
