"""Steady voltage-driven iteration with affine resistivity per material."""
from copy import deepcopy

import numpy as np

from . import solve as model


def solve(case, heater, coefficient_per_K, reference_K, range_K,
          tolerance_K=1e-7, relaxation=.5, max_iterations=60):
    """Resolve one DC heater against its own and other prescribed heat sources."""
    if case.get("kind") not in ("parts", "assembly"):
        raise ValueError("use parts or assembly")
    if (type(max_iterations) is not int or max_iterations < 1 or not 0 < relaxation <= 1
            or not 0 < tolerance_K < np.inf):
        raise ValueError("check relaxation, tolerance_K and max_iterations")
    request = deepcopy(case)
    named = request["kind"] == "parts"
    thermal = request["thermal"] if named else request
    if thermal.get("times_s") is not None:
        raise ValueError("electrothermal requires steady boundary conditions")
    spec = thermal["additional_sources"][heater]["joule"]
    if "cell_resistivity_factor" in spec:
        raise ValueError("supply base electrical conductivity at reference_K")
    materials = request["materials"] if named else request["structure"]["materials"]
    if named:
        if not isinstance(coefficient_per_K, dict) or set(coefficient_per_K) != set(materials):
            raise ValueError("give coefficient_per_K for each named material")
        coefficient_per_K = [coefficient_per_K[k] for k in materials]
    alpha = np.asarray(coefficient_per_K, float)
    bounds = np.asarray(range_K, float)
    if (bounds.shape != (2,) or not np.isfinite(bounds).all() or not 0 < bounds[0] < bounds[1]
            or not bounds[0] <= reference_K <= bounds[1] or alpha.shape != (len(materials),)
            or not np.isfinite(alpha).all()
            or np.any(1+alpha[:, None]*(bounds-reference_K) <= 0)):
        raise ValueError("need positive resistivity throughout range_K and reference_K inside")
    trace = []
    estimate = reference_K
    for _ in range(max_iterations):
        result = model(request)
        structure = result["case"]["structure"] if named else request["structure"]
        fields = result["fields"] if named else result
        temperature = np.asarray(fields["temperature_K"])
        if temperature.min() < bounds[0] or temperature.max() > bounds[1]:
            raise ValueError("electrothermal iterate outside resistivity range_K")
        average = temperature[structure["tetrahedra"]].mean(axis=1)
        increment = average-estimate
        error = float(np.max(abs(increment)))
        electric = fields["additional_projections"][heater]
        trace.append(dict(mismatch_K=error, power_W=electric["total_W"],
                          peak_K=float(temperature.max())))
        if error <= tolerance_K:
            return dict(iterations=trace, result=result, resolved_case=request)
        estimate = estimate+relaxation*increment
        factors = 1+alpha[structure["material_ids"]]*(estimate-reference_K)
        spec["cell_resistivity_factor"] = factors.tolist()
    raise RuntimeError(f"electrothermal iteration unresolved, final mismatch {error:g} K")
