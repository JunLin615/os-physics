"""Expose the same three rectangles during a finite synthetic shear swap."""
from functools import partial
import json
from math import isfinite
from pathlib import Path

from os_physics.stop_guide import _number
from .bow_heat_cells import assembly
from .bow_ramp import ramp


def study(case, n, p, m, q, duration_us, *, ends_us=(.25, 1., 4.), rtol=1e-9,
          density_kg_m3=2700., capacity_J_m3_K=2.4e6, conductivity_W_m_K=150.,
          film_W_m2_K=1e4, mass_per_s=1e6, reference_K=293.15):
    """Use constant properties and reversed shear springs."""
    material = dict(density_kg_m3=density_kg_m3, capacity_J_m3_K=capacity_J_m3_K,
                    conductivity_W_m_K=conductivity_W_m_K, film_W_m2_K=film_W_m2_K,
                    mass_per_s=mass_per_s, reference_K=reference_K)
    for key, value in material.items():
        if not _number(value) or value < 0 or (value == 0 and key not in ("mass_per_s", "film_W_m2_K")):
            raise ValueError(f"invalid {key}")
    if not ends_us or any(not isfinite(b) or b <= a for a, b in zip([0., *ends_us], ends_us)):
        raise ValueError("positive increasing exposure ends required")
    if any(key in case for key in ("switch", "history", "uncertainty")):
        raise ValueError("use a static case, the benchmark specifies the switch")
    forms = assembly(case, 1, 0, n=n, p=p, m=m, q=q, density=density_kg_m3,
                     heat_capacity=capacity_J_m3_K, conductivity=conductivity_W_m_K, film=film_W_m2_K)
    solve = partial(ramp, case, duration_us, assembly=lambda *_: forms,
                    reference=reference_K, damping=mass_per_s, thermal_degree=m*q, ends_us=ends_us, rtol=rtol)
    coupled, frozen = solve(), solve(feedback=False)
    delta = [a["mean_change_rad"]-b["mean_change_rad"]
             for a, b in zip(coupled, frozen, strict=True)]
    return dict(cells=n, order=p, heat_cells=m, heat_order=q, duration_us=duration_us,
                material=material, patches_m=case["patches_m"], rtol=rtol, feedback_rad=delta,
                coupled=coupled, frozen=frozen)


if __name__ == "__main__":
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["patches_m"] = [.00025, .0002, .0002]
    for n, p in ((3, 2), (2, 3)):
        for m, q in ((3, 2), (2, 3)):
            for duration in (.5, 2.):
                row = study(case, n, p, m, q, duration, ends_us=(.25,))
                print(json.dumps(row, allow_nan=False), flush=True)
