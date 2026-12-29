"""Coherent reflection over a triangular gauge with affine field weights."""
import argparse
import cmath
import json
from pathlib import Path

import numpy as np

from os_physics import solve
from .feedback_exchange import replay
from .feedback_phase import audit, reflection


def rule(order, weights):
    """Duffy map with normalized linear amplitude taper on the reference triangle."""
    w = np.asarray(weights, float)
    if (w.shape != (3,) or not np.isfinite(w).all() or w.min() < 0 or w.max() == 0
            or type(order) is not int or order < 2):
        raise ValueError("need three nonnegative weights of positive sum and order >= 2")
    x, g = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((1+x)/2, (1+x)/2, indexing="ij")
    u, v = u.ravel(), v.ravel()
    bary = np.column_stack(((1-u)*(1-v), u, (1-u)*v))
    mass = np.kron(g, g)*(1-u)*(bary @ (w/w.max()))
    return bary, mass/mass.sum()


def average(mass, shift, amplitude):
    wave = amplitude*np.exp(1j*shift)
    mean = mass @ wave
    absolute = mass @ abs(wave)
    if not np.isfinite([mean, absolute, mass @ shift]).all():
        raise ValueError("nonfinite reflection")
    row = dict(geometric_rad=float(mass @ shift), mean_r=[float(mean.real), float(mean.imag)],
               mean_reflectance=float(mass @ abs(wave)**2), coherent_reflectance=float(abs(mean)**2))
    if abs(mean) <= 1e-12*absolute:
        row["unresolved"] = "near cancellation of reflected fields"
    else:
        row["bench_phase_rad"] = cmath.phase(mean)
    return row


def study(archive, weights, orders, optical=None):
    result = replay(archive, include_fields=True)
    fields = result["assembly"]
    call = archive["calls"][-1]
    check = audit(call)
    query = call["query"]
    layer, = query["stack"]["layers"]
    wavelength = query["wavelength_nm"]
    case = archive["request"][0]
    body = case["structure"]
    face, = case["triangles"]
    vertices = np.asarray(body["nodes_m"])[face]
    motion = {k: fields["structure"][k] for k in ("displacement_m", "mid_edges", "mid_displacement_m")}
    rows = []
    for order in orders:
        bary, mass = rule(order, weights)
        points = (bary @ vertices).tolist()
        surface = solve(dict(kind="transfer", operation="surface", source="synthetic weighted gauge",
                             frame=body["frame"], mesh_frame=body["frame"], nodes_m=body["nodes_m"],
                             triangles=[face], temperature_K=fields["temperature_K"],
                             points_m=points, **motion))
        if surface["covered_indices"] != list(range(len(points))):
            raise ValueError("expected ordered complete coverage")
        shift = 4*np.pi*np.asarray(surface["displacement_m"])[:, 2]/(wavelength*1e-9)
        dt = np.asarray(surface["temperature_K"])-query["reference_K"]
        amplitude = np.array([reflection(layer["n"]+t*layer["dn_dK"],
                                         layer["thickness_nm"]*(1+t*layer["expansion_per_K"]),
                                         wavelength) for t in dt])
        row = dict(order=order, **average(mass, shift, amplitude))
        if optical is not None:
            response = optical(dict(query, points_m=points, surface=surface))
            waves = np.array([complex(*s["reference_r"]) for s in response["result"]["samples"]])
            if waves.shape != shift.shape or not np.isfinite(waves).all():
                raise ValueError("invalid optical field")
            row["max_complex_error"] = float(max(abs(waves-amplitude*np.exp(1j*shift))))
        rows.append(row)
    return dict(provenance=result["provenance"], archive_probe_error=check["max_complex_error"],
                weights=weights, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--weights", type=float, nargs=3, default=[1, 4, 1])
    parser.add_argument("--orders", type=int, nargs="+", default=[4, 8, 16])
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    optical = None
    if args.live:
        from os_photonics import solve as optical
    data = study(json.loads(args.file.read_text()), args.weights, args.orders, optical)
    if args.live:
        from .feedback_exchange import revision
        import os_photonics
        data["live_photonics"] = revision(os_photonics)
    print(json.dumps(data, allow_nan=False))
