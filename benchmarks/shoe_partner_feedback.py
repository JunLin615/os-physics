"""Thermal rebalancing of the sliding partner histories on both bodies."""
import json

import numpy as np

from .shoe_partner_temperature import thermal
from .shoe_strip_balance import stroke


def cycle(reentry="carried", *, share=.5, iterations=5, tolerance_K=1e-10,
          alpha_per_K=1e-5, clip_order=12, capture=None):
    if (type(iterations) is not int or iterations < 1 or not 0 < tolerance_K < np.inf
            or not np.isfinite(alpha_per_K) or not 0. <= share <= 1.):
        raise ValueError("positive iteration budget, tolerance, finite expansion and valid share required")
    shoe = np.zeros((3, 8))
    sheet = np.zeros((3, 4))
    rows = None
    history = []
    for _ in range(iterations):
        rows = stroke([0., 20e-6, 0.], entry=True, ramp=True, level=0,
                      force_fronts=[[-.001, .999, -1.001, -.001]], sample_normal=True,
                      platen=dict(E_Pa=7e9, sheet_n=1, alpha_per_K=alpha_per_K),
                      rock_rad=[-2e-5, 2e-5, -2e-5], lifts_m=[-.5e-6]*3,
                      repartner=True, clip_partner=True, resident_level=0,
                      reentry=reentry, path_rise_K=shoe, initial_motion=rows,
                      sheet_path_K=sheet if alpha_per_K else None)
        legs = thermal(rows, share=share, clip_order=clip_order)
        target = np.vstack([shoe[0], *[r["shoe_K"] for r in legs]])
        updated = np.vstack([sheet[0], *[r["platen_K"] for r in legs]])
        a, b = float(abs(shoe-target).max()), float(abs(sheet-updated).max())
        history.append(dict(shoe_update_K=a, platen_update_K=b, force_N=rows[-1]["force_N"],
                            residual_N=max(r["residual_N"][-1] for r in rows),
                            heat_defect_J=max(abs(v) for r in legs for v in r["residual_J"]),
                            work_J=[r["work_J"] for r in legs],
                            pressure_margin_N=min(r["cap_margin_N"] for r in rows),
                            unresolved_cap_N=max(r["unresolved_cap_N"] for r in legs)))
        if capture is not None:
            capture.update(rows=rows, legs=legs)
        shoe, sheet = target, updated
        if max(a, b) <= tolerance_K:
            break
    return dict(reentry=reentry, share=share, alpha_per_K=alpha_per_K, clip_order=clip_order,
                tolerance_K=tolerance_K, history=history, converged=max(a, b) <= tolerance_K,
                delta_work_J=np.subtract(history[-1]["work_J"], history[0]["work_J"]).tolist(),
                delta_force_N=np.subtract(history[-1]["force_N"], history[0]["force_N"]).tolist())


if __name__ == "__main__":
    print(json.dumps(cycle(), allow_nan=False))
