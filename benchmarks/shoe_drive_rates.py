"""Piecewise affine equilibrium of a compliant drive with moving Coulomb caps."""
import json

import numpy as np
from scipy.optimize import brentq


def segment(pressure_Pa, areas_m2, command_step_m, duration_s, drive_N_m, *,
            mu=.2, kt_Pa_m=1e12, initial_Pa=None, limit=1000, detail=True):
    """Resolve a linear signed pressure ramp and linear imposed motion."""
    p, area = np.asarray(pressure_Pa, float), np.asarray(areas_m2, float)
    shear = np.zeros_like(area) if initial_Pa is None else np.array(initial_Pa, float)
    if (area.ndim != 1 or not area.size or p.shape != (2, len(area))
            or shear.shape != area.shape or np.any(area <= 0)
            or any(not np.isfinite(v).all() for v in (p, area, shear, command_step_m))
            or any(not 0 < v < np.inf for v in (duration_s, mu, kt_Pa_m, drive_N_m))
            or np.any(abs(shear) > mu*np.maximum(0., p[0]))
            or type(limit) is not int or limit < 1):
        raise ValueError("invalid ramp, patch properties, initial shear or event budget")
    c0, c1 = mu*p
    slope = c1-c0
    crossing = (np.sign(c0)*np.sign(c1) < 0)
    edges = np.unique(np.r_[0., -c0[crossing]/slope[crossing], 1.])
    tol = 64*np.finfo(float).eps*np.maximum(abs(c0), abs(c1))
    loss = np.zeros_like(area)
    rows = []
    initial = shear.copy()
    work = 0.
    for start, stop in zip(edges, edges[1:]):
        closed = c0+slope*((start+stop)/2) > 0
        u = start
        while u < stop:
            if len(rows) >= limit:
                return dict(unresolved="event budget exhausted", intervals=rows)
            cap = np.maximum(0., c0+slope*u)
            upper = closed & (cap-shear <= tol)
            lower = closed & (cap+shear <= tol)
            # At a touching bound the rate can unload inward. At
            # re-entry both bounds apply to the first derivative.
            def rates(v):
                r = np.where(closed, kt_Pa_m*v, 0.)
                r[upper] = np.minimum(r[upper], slope[upper])
                r[lower] = np.maximum(r[lower], -slope[lower])
                return r

            def balance(v):
                return (v-command_step_m)+area@rates(v)/drive_N_m

            bound = 2*abs(balance(0.))
            v = brentq(balance, -bound, bound, xtol=1e-30) if bound else 0.
            r = rates(v)
            du = stop-u
            for sign, touching in ((1, upper), (-1, lower)):
                approach = sign*r-slope
                hits = closed & ~touching & (approach > 0)
                if hits.any():
                    du = min(du, ((cap-sign*shear)[hits]/approach[hits]).min())
            if u+du <= u:
                return dict(unresolved="indistinguishable event times", intervals=rows)
            end = min(u+du, stop)
            end_cap = np.maximum(0., c0+slope*end) if end < 1 else np.maximum(0., c1)
            updated = np.clip(shear+r*du, -end_cap, end_cap)
            speed = np.where(closed, abs(v-r/kt_Pa_m), 0.)
            slip = speed*du
            heat = area*slip*(cap+end_cap)/2
            loss += heat
            work += command_step_m*du*(area@(shear+updated))/2
            rows.append(dict(end_s=float(end*duration_s), contact_step_m=float(v*du),
                             residual_N=float(balance(v)*drive_N_m)))
            if detail:
                rows[-1].update(patch_J=heat.tolist(),
                                start_W=(area*speed*cap/duration_s).tolist(),
                                end_W=(area*speed*end_cap/duration_s).tolist())
            shear, u = updated, end

    def storage(q):
        return (area@q)**2/(2*drive_N_m)+area@(q**2)/(2*kt_Pa_m)

    return dict(intervals=rows, patch_J=loss.tolist(), shear_Pa=shear.tolist(), dissipated_J=float(loss.sum()),
                drive_work_J=float(work), residual_J=float(work-loss.sum()-storage(shear)+storage(initial)))


if __name__ == "__main__":
    print(json.dumps(segment([[5e6, 1e6], [-5e6, 2e6]], [5e-5]*2, 0., .001, 1e8,
                             initial_Pa=[5e5, 2e5]), allow_nan=False))
