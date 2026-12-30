"""Return both bodies' exchange and slip heating to the rocking shoe."""
import json

import numpy as np

from .shoe_strip_balance import stroke
from .shoe_strip_transfer import replay


def study(platen_K=10., bins=2, level=0, n=4, *, slip=True, slope_W_KN=.01,
          tolerance_K=1e-12, iterations=12, divisions=1, force_level=1):
    """Solve final shoe rise = replay(mechanics(final shoe rise)) in K."""
    if type(iterations) is not int or iterations < 1 or not 0 < tolerance_K < np.inf:
        raise ValueError("require positive tolerance and iteration budget")
    rise = None
    trace = []
    for _ in range(iterations):
        rows = stroke([0., -.04e-6, .12e-6], divisions, force_level, entry=True, ramp=True,
                      rock_rad=[-2e-5, 2e-5, -2e-5], final_rise_K=rise)
        heat = replay(rows, bins, level, n, slope_W_KN=slope_W_KN,
                      platen_K=platen_K, slip=slip, fields=True)
        target = np.asarray(heat["shoe_rise_K"])
        error = float(np.max(abs(target if rise is None else target-rise)))
        trace.append(dict(error_K=error, force_N=rows[-1]["force_N"],
                          residual_N=rows[-1]["residual_N"][-1], work_J=heat["work_J"],
                          shoe_out_J=heat["shoe_out_J"], pair_exceeded=heat["pair_exceeded"]))
        if error <= tolerance_K:
            break
        rise = target
    return dict(divisions=divisions, force_level=force_level, slip_chart=slip, tolerance_K=tolerance_K,
                converged=error <= tolerance_K, trace=trace, heat=heat,
                delta_force_N=np.subtract(trace[-1]["force_N"], trace[0]["force_N"]).tolist(),
                delta_work_J=trace[-1]["work_J"]-trace[0]["work_J"])


if __name__ == "__main__":
    for platen, bins, level, n, slip in (
            (10., 2, 0, 4, False), (10., 2, 0, 4, True), (-10., 2, 0, 4, True),
            (10., 4, 0, 4, True), (10., 2, 1, 4, True), (10., 2, 0, 8, True)):
        print(json.dumps(study(platen, bins, level, n, slip=slip), allow_nan=False))
