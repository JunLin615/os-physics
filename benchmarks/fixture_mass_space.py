"""Check the damping contrast at common temperature under changed mechanical layers."""
import argparse
import json

import numpy as np

from .fixture_initial_ramp import prepare
from .fixture_mass_aperture import aperture as weights, pitch, readout
from .fixture_mass_rk import integrate, model


def remesh(run, layers, reverse):
    """Preserve temperature at coarse x,y nodes, linear through thickness."""
    if type(layers) is not int or layers < 1 or type(reverse) is not bool:
        raise ValueError("positive mechanical depth count and boolean reversal required")
    nx, ny, _ = run["mechanical"]
    tx, ty, tz = run["thermal"]
    if tx % nx or ty % ny or tz != 1:
        raise ValueError("require nested in-plane nodes and one thermal layer")
    return dict(run, mechanical=(nx, ny, layers), reverse_z=reverse)


def in_plane(run, factor, resample=False):
    """Compare nested Q1 prolongation and resampling on registered thermal vertices."""
    if type(factor) is not int or factor < 1 or type(resample) is not bool:
        raise ValueError("positive plane factor and boolean resampling required")
    nx, ny, nz = run["mechanical"]
    tx, ty, tz = run["thermal"]
    if tx % nx or ty % ny or tz != 1:
        raise ValueError("require nested in-plane nodes and one thermal layer")
    mechanical = nx*factor, ny*factor, nz
    if resample:
        if tx % mechanical[0] or ty % mechanical[1]:
            raise ValueError("resampling requires nested thermal vertices")
        return dict(run, mechanical=mechanical)
    if factor == 1:
        return run
    from .fixture_sampling import prolong

    coarse = nx, ny, 1
    thermal = nx*factor, ny*factor, 1
    grid = np.asarray(run["thermal_delta_K"]).reshape(2, ty+1, tx+1)
    selected = grid[:, ::ty//ny, ::tx//nx].ravel()
    field = prolong(coarse, selected, thermal)
    return dict(run, mechanical=mechanical, thermal=thermal, thermal_delta_K=field.tolist())


def check(layers=(1, 2, 4), betas=(0., 1.8e-8), tolerance=1.e-8, live=False,
          plane_factor=1, resample=False, aperture=False, unpin=False, pad_ratio=0.):
    if (not layers or any(type(n) is not int or n < 1 for n in layers)
            or not betas or not all(0 <= beta < np.inf for beta in betas)
            or not 1.e-13 <= tolerance < 1.):
        raise ValueError("positive layers, nonnegative beta and tolerance in [1e-13, 1) required")
    run = prepare()
    if "unresolved" in run:
        return run
    source = run["thermal"]
    run = in_plane(run, plane_factor, resample)
    gate, duration = (5.e-7, 1.5e-6), 6.e-6
    rows = []
    for n in layers:
        for reverse in (False, True):
            case = remesh(run, n, reverse)
            row = dict(mechanical=case["mechanical"], reverse_z=reverse, cases=[])
            rows.append(row)
            patch = []

            def register(body, free, volume):
                patch.extend([weights(body)[free], pitch(body, volume)[free]])

            try:
                dynamics, probe, residual = model(
                    case, geometry=register if aperture else None, unpin=unpin, pad_ratio=pad_ratio)
            except ArithmeticError as exc:
                row.update(unresolved=str(exc))
                continue
            row.update(free=len(probe), initial_residual_N=residual)
            for beta in betas:
                pair = dict(beta_s=beta)
                row["cases"].append(pair)
                try:
                    for name, alpha in (("baseline", 0.), ("damped", 635.18)):
                        acc = dynamics(alpha, beta, not live)
                        dense = {}

                        def observe(sol):
                            probes = np.stack((probe, *patch))
                            point, area, rigid = readout(sol, probes, np.array(gate)/duration)
                            dense.update(point_nrad=point, area_nrad=area, pitch_nrad=rigid)

                        pair[name] = integrate(acc, probe, duration, gate, tolerance,
                                               observe=observe if aperture else None)
                        if aperture:
                            pair[name]["dense"] = dense
                    if aperture:
                        for key in ("area_nrad", "point_nrad", "pitch_nrad"):
                            pair[key] = pair["damped"]["dense"][key]-pair["baseline"]["dense"][key]
                        for name in ("area", "point"):
                            pair[name+"_residual_nrad"] = pair[name+"_nrad"]-pair["pitch_nrad"]
                    pair["change_nrad"] = pair["damped"]["mean_nrad"]-pair["baseline"]["mean_nrad"]
                except ArithmeticError as exc:
                    pair.update(unresolved=str(exc))
    return dict(thermal_source=source, thermal=run["thermal"], resample=resample,
                plane_factor=plane_factor, unpin=unpin, gate_s=gate, duration_s=duration, frozen=not live,
                tolerance=tolerance, pad_ratio=pad_ratio, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layers", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--betas", type=float, nargs="+", default=[0., 1.8e-8])
    p.add_argument("--tolerance", type=float, default=1.e-8)
    p.add_argument("--plane-factor", type=int, default=1)
    p.add_argument("--resample", action="store_true")
    p.add_argument("--pad-ratio", type=float, default=0.)
    p.add_argument("--unpin", action="store_true")
    p.add_argument("--aperture", action="store_true")
    p.add_argument("--live", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
