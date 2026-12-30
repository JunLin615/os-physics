"""Replay whole cycles with a common material quadrature, including edge exits."""
import argparse
import json
import math

import numpy as np

from os_physics.contact_path_error import bound
from os_physics.contact_trace import trace
from os_physics.surface_contact import _interior
from .shoe_partner_full import _samples
from .shoe_partner_trajectory import study


def compare(paths, rule="corrected", level=0, steps=1):
    """Use one history's final partition for every leg of every history."""
    if (type(level) is not int or level < 0 or type(steps) is not int or steps <= 0
            or rule not in paths or any(len(rows) < 3 or len(rows)%2 == 0 for rows in paths.values())):
        raise ValueError("need equal stroke lengths, a rule source, nonnegative level and positive steps")
    reference = paths[rule][-1]
    state = reference["partner"]
    yz = np.asarray(reference["yz_m"])
    faces = np.asarray(reference["local_faces"])
    kn, kt, mu = state["kn_Pa_m"], state["kt_Pa_m"], reference["mu"]
    reentry = state["resident"]["reentry"]
    geometry = {}
    for name, rows in paths.items():
        if any(r["partner"]["resident"]["reentry"] != reentry for r in rows[1:]):
            raise ValueError("use one reentry rule")
        if any(not np.array_equal(r["yz_m"], yz) or not np.array_equal(r["local_faces"], faces)
               or r["mu"] != mu or r["partner"]["kn_Pa_m"] != kn
               or r["partner"]["kt_Pa_m"] != kt for r in rows):
            raise ValueError("one material chart and law required")
        geometry[name] = [np.asarray([r["partner"][k] for r in rows])
                          for k in ("shoe_xyz_m", "platen_xyz_m")]
    samples = list(_samples(yz, faces, *geometry[rule], kn, _interior(level), True))
    area = math.fsum(p[4] for p in samples)
    if not math.isclose(area, state["clipped"]["reference_m2"], rel_tol=1e-10):
        raise ArithmeticError("incomplete reference quadrature")

    cases = {}
    for name, (shoe, platen) in geometry.items():
        work = np.zeros(2)
        radius = np.zeros(2)
        entry = 0.
        for face, _, N, _, w, _, _ in samples:
            point = N @ shoe[:, face]
            data = trace(yz, faces, platen, point, N @ yz[face], kn, kt, mu,
                         steps=steps, reentry=reentry)
            limits = bound(yz, faces, platen, point, kn, kt, mu, steps=steps)
            work += w*np.reshape(data["loss_J_m2"], (2, -1)).sum(axis=1)
            radius += w*np.reshape(limits["leg_work_J_m2"], (2, -1)).sum(axis=1)
            if any(e["kind"] == "entry" for e in data["edges"]):
                entry += w
        cases[name] = dict(work_J=work.tolist(), radius_J=radius.tolist(),
                           total_J=float(work.sum()), total_radius_J=float(radius.sum()),
                           loaded_entry_m2=float(entry))
    return dict(rule=rule, level=level, steps=steps, samples=len(samples),
                area_m2=area, reentry=reentry, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reentry", choices=["carried", "reset"], default="reset")
    parser.add_argument("--level", type=int, default=0)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--paths", help="read supplied histories instead of solving again")
    args = parser.parse_args()
    paths = {}
    if args.paths:
        with open(args.paths, encoding="utf-8") as stream:
            paths = json.load(stream)
        if set(paths) not in ({"original", "split"}, {"original", "split", "corrected"}) or any(
                rows[-1]["partner"]["resident"]["reentry"] != args.reentry for rows in paths.values()):
            raise ValueError("need matching trajectories with requested reentry law")
    else:
        result = study(args.reentry, paths=paths)
        if not paths or not result["refined"]["converged"]:
            raise ArithmeticError("unresolved mechanical path")
    for rule in paths:
        print(json.dumps(compare(paths, rule, args.level, args.steps), allow_nan=False), flush=True)
