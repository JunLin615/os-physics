"""Cross thermal or mechanical refinement with a registered net-zero heat pulse."""
import argparse
import json

import numpy as np

from .fixture_dynamic_cross import AXES as MESH_AXES
from .fixture_live import stations
from .fixture_perturbation import compare, study


JOINT = {"coupled_layers": ("thermal_layers", "mechanical_layers"),
         "coupled_plane": ("thermal_plane", "mechanical_plane"),
         "coupled_all": MESH_AXES}
AXES = (*MESH_AXES, "front_depth", *JOINT)


def redistribute(counts, energy):
    """Uniform transfer between adjacent 2 by 4 mm rectangles on z=0."""
    nx, ny, nz = counts
    if (any(type(n) is not int or n < 1 for n in counts)
            or nx % 10 or ny % 2 or not np.isfinite(energy)):
        raise ValueError("align both patch edges and supply finite energy")
    load = np.zeros((nz+1, ny+1, nx+1))
    # P1 triangles share the low-low to high-high diagonal. A linear
    # test function integrates to one third of each incident area.
    cell = energy/((nx//10)*(ny//2))
    for j in range(ny//2):
        for i in range(8*nx//10, nx):
            signed = cell if i >= 9*nx//10 else -cell
            load[0, j:j+2, i:i+2] += signed*np.array([[2., 1.], [1., 2.]])/6
    return load.ravel()


def interaction(rows):
    """Space change at half dt minus space change at full dt."""
    out = []
    for phase in (1, 2):
        def sample(key):
            row = rows[key]
            return row["history"][phase*row["pulse_steps"]-1]
        entry = {}
        for name in ("reaction_change_N", "tilt_change_nrad", "station_change_K",
                     "fixed_path_K", "pressure_feedback_K"):
            base, space, time, both = [np.asarray(sample(k)[name])
                                       for k in ("base", "space", "time", "both")]
            entry[name] = ((both-time)-(space-base)).tolist()
        out.append(dict(time_s=phase*3.e-6, **entry))
    return out


def cross(axis, *, counts=(1, 1, 1, 1), substeps=1, energy=1.e-7, mass="consistent", depth=2,
          angle_traces=None, alpha_per_s=0., beta_s=0.):
    if (axis not in AXES or len(counts) != 4 or type(depth) is not int or depth < 0
            or any(type(n) is not int or n < 1 for n in (*counts, substeps))):
        raise ValueError("check mesh axis, counts and steps per pulse")
    if not all(0 <= v < np.inf for v in (alpha_per_s, beta_s)):
        raise ValueError("nonnegative finite Rayleigh coefficients required")
    rows = {}
    out = dict(axis=axis, counts=counts, mass=mass, depth=depth, transfer_J=energy,
               substeps=substeps, stations_m=stations().tolist(), rows=rows)
    if alpha_per_s or beta_s:
        out.update(alpha_per_s=alpha_per_s, beta_s=beta_s)
    for factor, names in ((1, ("base", "time")), (2, ("space", "both"))):
        size = list(counts)
        local_depth = depth
        if axis == "front_depth" or axis in JOINT:
            # One more active-front bisection on the refined trajectory.
            local_depth += factor-1
        if axis != "front_depth":
            for direction in JOINT.get(axis, (axis,)):
                size[MESH_AXES.index(direction)] *= factor
        p, n = size[:2]
        pulse = redistribute((10*p, 2*p, n), energy)
        run = study("P1", *size, trilinear=True, include_temperature=True, heater_W=1.e-5,
                    initial_delta_K=np.full(len(pulse), .1), cut_order=12)
        for name, steps in zip(names, (substeps, 2*substeps)):
            if "unresolved" in run:
                rows[name] = dict(unresolved=run["unresolved"], source=run)
                continue
            rows[name] = compare(run, pulse, 2*steps, 6.e-6, pulse_steps=steps,
                                 angle_trace=None if angle_traces is None else angle_traces.setdefault(name, []),
                                 mass=mass, density=2700., heat_space_order=4, front_depth=local_depth,
                                 alpha_per_s=alpha_per_s, beta_s=beta_s)
    if any("unresolved" in v for v in rows.values()):
        return dict(out, unresolved="incomplete coupled histories")
    return dict(out, interaction=interaction(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("axis", choices=AXES)
    parser.add_argument("--counts", type=int, nargs=4, default=(1, 1, 1, 1))
    parser.add_argument("--substeps", type=int, default=1)
    parser.add_argument("--energy", type=float, default=1.e-7)
    parser.add_argument("--mass", choices=("lumped", "consistent"), default="consistent")
    parser.add_argument("--alpha-per-s", type=float, default=0.)
    parser.add_argument("--beta-s", type=float, default=0.)
    parser.add_argument("--depth", type=int, default=2)
    print(json.dumps(cross(**vars(parser.parse_args())), allow_nan=False))
