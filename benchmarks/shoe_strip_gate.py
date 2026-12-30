"""Cross remapped initial heat and contact history on a shared exposure grid."""
import json

import numpy as np
from scipy.sparse import diags

from os_physics import _sparse, assembly, mesh
from os_physics.contact_heat import interval
from os_physics.surface_contact import _interior
from .shoe_strip_balance import stroke
from .shoe_strip_factor import _prolong, _strip
from .shoe_strip_ramp import _pieces, _point


def _heat(histories, final, bins, level):
    # Both histories are already interpolated to the terminal mesh.
    # Cut by the union of all pressure fronts, including the common end.
    yz = np.array(final["yz_m"])
    fields = [(np.array([r["signed_Pa"] for r in rows+[final]]),
               np.array([r["trial_Pa"] for r in rows+[final]])) for rows in histories]
    fronts = np.unique(np.vstack([p for p, _ in fields]), axis=0)
    rule = _interior(level)
    heat = np.zeros((2, bins, len(yz)))
    force = np.zeros((2, 2))
    count = 0
    for face in np.array(final["local_faces"]):
        area = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))/2
        for tri in _pieces(fronts[:, face]):
            weight = area*abs(np.linalg.det(tri))/len(rule)
            for N in rule @ tri:
                if not weight or max(fronts[:, face] @ N) <= 0:
                    continue
                count += 1
                for i, (p, t) in enumerate(fields):
                    pressure = p[:, face] @ N
                    trial = np.einsum("ijk,j->ik", t[:, face], N)
                    work, shear, _ = _point(np.r_[pressure[0], np.linspace(*pressure[1:], bins+1)],
                                            np.vstack([trial[0], np.linspace(*trial[1:], bins+1)]),
                                            final["mu"], 1e12)
                    heat[i][:, face] += weight*np.outer(work[1:].sum(axis=1), N)
                    force[i] += weight*shear
    return heat, force, count


def _solve(grid, histories, final, bins, level, width_m):
    heat, force, points = _heat(histories, final, bins, level)
    x, cells = np.array(grid["nodes_m"]), np.array(grid["tetrahedra"])
    H, _, mass = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]), [0., 1.], [1e6])
    nodes = final["nodes"]
    dt = .001/bins

    def run(i, thermal):
        start = thermal[-1]
        rise = np.array(start["rise_K"])
        transfer = float(mass @ rise-start["energy_J"])
        p = np.zeros((bins+1, len(x)))
        p[:, nodes] = np.linspace(histories[i][-1]["signed_Pa"], final["signed_Pa"], bins+1)
        values = [_strip(start, width_m)]
        bath = 0.
        for j, load in enumerate(heat[i]):
            a, b = interval(x, grid["faces"]["x+"], p[j], p[j+1], .01, order=4)
            prior = a @ rise
            rhs = mass*rise-dt*prior
            rhs[nodes] += load
            rise = _sparse.factor(diags(mass)+dt*(H+b), "check thermal storage")(rhs)
            bath += dt*(prior+b @ rise).sum()
            values.append(_strip(dict(final, rise_K=rise), width_m))
        exposure = (.5*(values[0]+values[-1])+sum(values[1:-1]))/bins
        return dict(exposure_K=exposure, end_K=values[-1], bath_J=float(bath),
                    transfer_defect_J=transfer,
                    balance_defect_J=float(start["energy_J"]+heat[i].sum()-mass @ rise-bath))

    cases = [[run(i, thermal) for i in range(2)] for thermal in histories]
    a, b, c, d = [r["exposure_K"] for row in cases for r in row]
    return dict(bins=bins, level=level, points=points, width_m=width_m,
                source_J=heat.sum(axis=(1, 2)).tolist(),
                shear_change_N=(force-final["force_N"][1:]).tolist(),
                by_thermal_mechanical=cases,
                exposure_change_K=dict(thermal=c-a, mechanical=b-a, interaction=(d-c)-(b-a),
                                       total=d-a))


def compare(source=1, target=2, schedules=((4, 0), (8, 0), (8, 1)), width_m=.001, fixed=False):
    if not 0 < width_m <= .01 or not schedules or any(
            type(n) is not int or n < 1 or type(k) is not int or k < 0 for n, k in schedules):
        raise ValueError("covered positive width, positive bins and nonnegative levels required")
    options = dict(entry=True, ramp=True, level=0, exchange_order=4, tolerance_K=1e-16,
                   fixed=fixed, relaxation=1. if fixed else .5)
    prior = stroke([.16e-6, .12e-6], source, rock_rad=[-2e-5, 2e-5], durations_s=[.001]*2, **options)
    rows = stroke([.16e-6, .12e-6, .28e-6], target, rock_rad=[-2e-5, 2e-5, -2e-5],
                  durations_s=[.001]*3, **options)
    histories = [_prolong(r, target) for r in (prior, rows[:-1])]
    grid = mesh.solve([target]*3, [.02, .01, .01], "shoe")
    return dict(source=source, target=target, fixed=fixed,
                pair_exceeded=any(r["pair_exceeded"] for r in prior+rows),
                cases=[_solve(grid, histories, rows[-1], n, k, width_m) for n, k in schedules])


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
