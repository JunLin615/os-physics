"""Separate mechanical, thermal and slip clocks on a rocking shoe."""
import json
import math

import numpy as np

from .shoe_strip_balance import stroke
from .shoe_strip_transfer import replay


def path(steps=2, bins=1, chords=1, *, level=0, force_level=1, n=4,
         platen_K=10., tolerance_K=1e-12, iterations=12, fronts=None, capture=None, share=.5,
         force_fronts=None, sample_normal=False, report_slip=False, platen=None,
         relaxation=.5, mechanical_iterations=80, local=False, repartner=False, clip_partner=False):
    """Iterate the complete final 1 ms, replaying each prefix from cold anchors."""
    if (any(type(k) is not int or k < 1 for k in (iterations, steps, bins, chords))
            or not 0 < tolerance_K < math.inf or not math.isfinite(platen_K)):
        raise ValueError("positive budget, counts, tolerance and finite platen rise required")
    if report_slip and fronts is None:
        raise ValueError("slip contrasts require common thermal points")
    if repartner and (level != force_level or fronts is None
                      or not np.array_equal(fronts, force_fronts)):
        raise ValueError("updated partner paths require common mechanical and thermal samples")
    shifts = np.r_[0., np.linspace(-.04e-6, .12e-6, steps+1)]
    rocks = np.r_[-2e-5, np.linspace(2e-5, -2e-5, steps+1)]
    rises = np.zeros((steps+2, 8))
    sheets = None
    if platen is not None and platen.get("alpha_per_K"):
        platen = dict(platen, sheet_n=n)
        sheets = np.full((steps+2, (n+1)**2), platen_K, dtype=float)
    trace = []
    for _ in range(iterations):
        rows = stroke(shifts, level=force_level, entry=True, ramp=True, rock_rad=rocks,
                      path_rise_K=rises, platen=platen, sheet_path_K=sheets, relaxation=relaxation,
                      iterations=mechanical_iterations,
                      force_fronts=force_fronts, sample_normal=sample_normal, repartner=repartner,
                      clip_partner=clip_partner)
        if capture is not None:
            if not trace:
                capture["cold"] = rows
            capture["live"] = rows
        target = np.zeros_like(rises)
        if sheets is not None:
            updated = sheets.copy()
        plate = platen_K
        segments = []
        for j in range(2, len(rows)):
            # All prior pressure and trial fields reconstruct the friction
            # history on the quadrature points of the current segment.
            heat = replay(rows[:j+1], bins, level, n, slip=True, fields=True,
                          chords=chords, duration_s=.001/steps, fronts=fronts, share=share,
                          shoe_K=target[j-1], platen_K=plate, local=local)
            target[j] = heat["shoe_rise_K"]
            plate = heat["platen_rise_K"]
            if sheets is not None:
                updated[j] = plate
            segments.append(dict(time_s=(j-1)*.001/steps, force_N=rows[j]["force_N"],
                                 residual_N=rows[j]["residual_N"][-1], heat=heat))
        error = float(abs(target-rises).max())
        trace.append(dict(update_K=error, force_N=rows[-1]["force_N"],
                          pair_exceeded=any(r["pair_exceeded"] for r in rows),
                          work_J=math.fsum(s["heat"]["work_J"] for s in segments),
                          shoe_out_J=math.fsum(s["heat"]["shoe_out_J"] for s in segments)))
        if repartner:
            trace[-1]["min_cap_margin_N"] = min(r["cap_margin_N"] for r in rows)
            trace[-1]["resultant_cap_exceeded"] = trace[-1]["min_cap_margin_N"] < 0.
            trace[-1]["max_uncovered_m2"] = max(r["partner"]["clipped"]["uncovered_m2"] for r in rows)
        if sheets is not None:
            change = float(abs(updated-sheets).max())
            error = max(error, change)
            trace[-1].update(shoe_update_K=trace[-1]["update_K"], platen_update_K=change,
                             update_K=error)
            sheets = updated
        if report_slip:
            trace[-1]["face_mean_slip_chord_m"] = math.fsum(
                s["heat"]["slip_chord_integral_m3"] for s in segments)/1e-4
        if error <= tolerance_K:
            break
        rises = target
    return dict(steps=steps, bins=bins, chords=chords, level=level, force_level=force_level,
                n=n, platen_K=platen_K, tolerance_K=tolerance_K, converged=error <= tolerance_K,
                trace=trace, segments=segments, platen=platen, repartner=repartner, clip_partner=clip_partner,
                delta_force_N=np.subtract(trace[-1]["force_N"], trace[0]["force_N"]).tolist(),
                delta_work_J=trace[-1]["work_J"]-trace[0]["work_J"])


if __name__ == "__main__":
    for settings in ((1, 2, 2), (2, 1, 2), (2, 2, 1), (2, 2, 2), (4, 1, 1)):
        print(json.dumps(path(*settings), allow_nan=False), flush=True)
