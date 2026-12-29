"""Look for contact missed between ODE event checks after a bath change."""
import json

import numpy as np
from scipy.interpolate import CubicSpline

from .shoe_restart import coupon, reference
from .shoe_zeros import events, point_pressure


def peaks(times, pressure):
    """Interior maxima hidden in nonpositive sample spans. Proposals only."""
    curve = CubicSpline(times, pressure, extrapolate=False)
    result = []
    for t in curve.derivative().roots():
        if not np.isfinite(t) or not times[0] < t < times[-1] or curve(t, 2) >= 0:
            continue
        k = np.searchsorted(times, t)
        if max(pressure[k-1], pressure[k]) <= 0:
            result.append(dict(span_s=[float(times[k-1]), float(times[k])],
                               time_s=float(t), predicted_Pa=float(curve(t))))
    return result


def audit(y_um=4916.422, segments=48, subdivisions=64):
    if (type(segments) is not int or segments < 3
            or type(subdivisions) is not int or subdivisions < 2):
        raise ValueError("need at least three segments and two check subdivisions")
    gap = 5.04e-6
    model, _ = coupon(gap_m=gap)
    settings = dict(mesh=model["structure"], gap_m=gap, point_m=[.02, y_um*1e-6, 0.],
                    baths=[(.25, 290.), (1., 305.)])

    def sample(times, condensed):
        run = reference(**settings, condensed=condensed, sample_s=times,
                        rtol=1e-10 if condensed else 1e-12)
        values = [point_pressure(row, run["vertices"], np.asarray(run["weights"]))
                  for row in run["samples"]]
        return values, [t for t in run["switch_s"] if t >= .25]

    times = np.linspace(.25, 1., segments+1)
    report = dict(y_um=y_um, segments=segments, subdivisions=subdivisions)
    try:
        pressure, switches = sample(times, True)
        proposals = peaks(times, pressure)
        report.update(ode_events_s=switches, linear_events=events(times, pressure),
                      max_sample_Pa=max(pressure), proposals=proposals)
        for row in proposals:
            # Keep both endpoints. Check the interpolated peak and a local
            # grid by restarting the full evolution without condensation.
            grid = np.unique(np.r_[np.linspace(*row["span_s"], subdivisions+1), row["time_s"]])
            p, other = sample(grid, False)
            brackets = [grid[i:i+2].tolist() for i in range(len(grid)-1)
                        if (p[i] > 0) != (p[i+1] > 0)]
            crossings = events(grid, p)
            row.update(checked_peak_Pa=p[np.searchsorted(grid, row["time_s"])],
                       check_max_Pa=max(p), full_ode_events_s=other,
                       brackets_s=brackets, checked_events=crossings, status="unresolved")
            if p[0] < 0 and p[-1] < 0 and [x["entering"] for x in crossings] == [True, False]:
                row.update(status="positive_between_negative_samples",
                           linear_duration_s=crossings[1]["time_s"]-crossings[0]["time_s"])
    except (RuntimeError, ValueError) as exc:
        report["unresolved"] = str(exc)
    return report


if __name__ == "__main__":
    for y in (4916.421, 4916.422):
        for n in (16, 64, 256):
            print(json.dumps(audit(y, subdivisions=n), allow_nan=False), flush=True)
