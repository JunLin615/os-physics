"""Steady thermoelastic feedback through force-dependent thermal contacts."""
import numpy as np
from . import thermal, contact


def solve(network, structure, sections, interfaces, reference_K, frame, source,
          relaxation=.5, tolerance_K=1e-8, max_iterations=100):
    """Damped fixed point on nodal temperatures for one loading event."""
    if not source or not frame or reference_K <= 0 or not 0 < relaxation <= 1 or tolerance_K <= 0:
        raise ValueError("check source, frame, reference_K, relaxation and tolerance_K")
    if type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer")
    if len(structure["load_steps"]) != 1 or len(structure["elements"]) != len(sections):
        raise ValueError("one contact load step and one section per member required")
    if not interfaces or network.get("times_s") is not None or network.get("grid") is not None:
        raise ValueError("supply interfaces and a steady nodal network")
    T = np.full(len(network["power_W"]), float(reference_K))
    for low,high,depth in sections:
        if depth <= 0 or any(type(i) is not int or not 0 <= i < len(T) for i in (low,high)):
            raise ValueError("check thermal section node IDs and thickness")
    trace = []
    for _ in range(max_iterations):
        elements = []
        for member,(lo,hi,depth) in zip(structure["elements"],sections):
            if "alpha_per_K" not in member or {"delta_K","gradient_K_m"} & member.keys():
                raise ValueError("supply alpha_per_K, section temperatures come from network")
            elements.append(dict(member, delta_K=(T[lo]+T[hi])/2-reference_K,
                                 gradient_K_m=(T[hi]-T[lo])/depth))
        # Rebuild from the unloaded state to avoid treating iterations as slip history.
        model = contact.solve(**dict(structure, elements=elements))
        state = model["history"][0]
        links = list(network.get("links", []))
        conductance = []
        for index,i,j,background,slope in interfaces:
            if (type(index) is not int or not 0 <= index < len(state["contacts"])
                    or min(background,slope)<0 or i == j
                    or any(type(v) is not int or not 0 <= v < len(T) for v in (i,j))):
                raise ValueError("check contact ID, thermal nodes and conductance coefficients")
            G = background + slope * state["contacts"][index]["normal_N"]
            if G:
                links.append([i,j,G])
            conductance.append(G)
        heat = thermal.solve(**dict(network, links=links))
        change = np.asarray(heat["temperature_K"]) - T
        norm = float(np.max(abs(change)))
        trace.append(dict(mismatch_K=norm, conductance_W_K=conductance))
        if norm <= tolerance_K:
            return dict(thermal=heat, structure=model, trace=trace, frame=frame, source=source,
                        mechanical_temperature_K=T.tolist(), mismatch_K=norm)
        T += relaxation * change
    raise RuntimeError(f"joint mismatch {norm:g} K, check open-state cooling or reduce relaxation")
