"""Recheck fixed modal exchanges with independent y and z drive gains."""
import argparse
from fractions import Fraction as Q
import json
import numpy as np

from os_physics.modal_reduction import clock_drive_envelope, drive_envelope, scan
from .base_probe_gap import upward, root_upper
from .base_probe_panel import problem

CUTS = [120, (91, 92, 120, 168, 169), (115, 117, 120, 127, 128, 167, 168)]


def study(mirror="", bits=128, counts=CUTS, affine=False):
    results = []
    for drive in ((1, 0), (0, 1)):
        (probe, _, _, regions, m, k, square, modes, times,
         loads, read, force, projection, decay) = problem(0, drive=drive, mirror=mirror)
        results.append(scan(m, k, square, modes, counts, times, loads, read, force,
                            projection, decay, probe["windows_s"], probe["readout"]["tau_s"],
                            mass_per_s=20, stiffness_s=Q(1, 10000),
                            offset_s=(0, Q(1, 50000)), rate=(Q(9999, 10000), Q(10001, 10000)),
                            contrasts=np.vstack((np.eye(5), [0, -1, 1, 0, 0])), bits=bits, affine=affine))
    points = [p for _, vertices, _ in regions for p in [None, *vertices]]
    for count in counts:
        if any("unresolved" in r[count] for r in results):
            yield dict(mirror=mirror, count=count, unresolved=True)
            continue
        key, width = ("affine_m", 4) if affine else ("intervals_m", 2)
        boxes = np.array([r[count][key] for r in results], object).reshape(2, -1, width)
        envelope = clock_drive_envelope if affine else drive_envelope
        for domain in ("ball", "box"):
            out = envelope(boxes, domain=domain)
            lo, hi = out["peak_m2"]
            point, gate = divmod(out["objective"], 6)
            yield dict(mirror=mirror, count=count, domain=domain,
                       peak_m=[-upward(-lo/root_upper(lo)) if lo else 0., upward(root_upper(hi))],
                       row=point, vertex_mm=points[point], gate_index=gate,
                       gain_ray=list(map(float, out["gain_ray"])),
                       **({"clock_corner": out["clock_corner"]} if affine else {}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirror", default="")
    parser.add_argument("--affine", action="store_true")
    for row in study(**vars(parser.parse_args())):
        print(json.dumps(row, default=str, allow_nan=False), flush=True)
