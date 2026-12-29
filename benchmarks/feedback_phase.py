"""Independent single-film check for the final probe in a saved gauge exchange."""
import argparse
import cmath
import json
from math import isfinite, pi
from pathlib import Path

from .feedback_exchange import replay


def reflection(index, thickness_nm, wavelength_nm):
    """Sum all internally reflected waves in one transparent layer in air."""
    if not (0 < index < float("inf") and 0 <= thickness_nm < float("inf")
            and 0 < wavelength_nm < float("inf")):
        raise ValueError("need a positive real index, nonnegative thickness and positive wavelength")
    r = (1-index)/(1+index)
    loop = cmath.exp(4j*pi*index*thickness_nm/wavelength_nm)
    return r*(1-loop)/(1-r*r*loop)


def audit(call):
    query = call["query"]
    surface = query["surface"]
    stack = query["stack"]
    if (query["task"] != "thermo" or query["angle_deg"] != 0 or query["polarization"] != "s"
            or stack.get("incident_n", 1) != 1 or stack["substrate_n"] != 1
            or len(stack["layers"]) != 1 or surface["frame"] != "bench"):
        raise ValueError("expected a normal-incidence single layer in air on the bench")
    layer, = stack["layers"]
    if set(layer) != {"n", "thickness_nm", "dn_dK", "expansion_per_K"}:
        raise ValueError("expected a transparent layer with linear thermal laws")
    samples = call["response"]["result"]["samples"]
    ids = surface["covered_indices"]
    if (not ids or sorted(ids) != list(range(len(query["points_m"])))
            or surface["uncovered_indices"] or len(samples) != len(ids)):
        raise ValueError("expected complete, unique probe coverage")
    wavelength = query["wavelength_nm"]
    cold = reflection(layer["n"], layer["thickness_nm"], wavelength)
    if abs(cold) < 1e-14:
        raise ValueError("cold reflection phase unresolved near a null")
    rows = []
    for i, temp, displacement in zip(ids, surface["temperature_K"], surface["displacement_m"],
                                     strict=True):
        dt = temp-query["reference_K"]
        hot = reflection(layer["n"]+dt*layer["dn_dK"],
                         layer["thickness_nm"]*(1+dt*layer["expansion_per_K"]), wavelength)
        if abs(hot) < 1e-14:
            raise ValueError("hot reflection phase unresolved near a null")
        shift = 4*pi*displacement[2]/(wavelength*1e-9)
        local = complex(*samples[i]["response"]["r"])
        bench = complex(*samples[i]["reference_r"])
        row = dict(index=i, material_rad=cmath.phase(hot/cold), shift_rad=shift,
                   local_error=abs(hot-local), bench_error=abs(hot*cmath.exp(1j*shift)-bench))
        if not all(map(isfinite, row.values())):
            raise ValueError("nonfinite optical comparison")
        rows.append(row)
    return dict(samples=rows, max_complex_error=max(max(r["local_error"], r["bench_error"])
                                                  for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    archive = json.loads(parser.parse_args().file.read_text(encoding="utf8"))
    result = replay(archive)
    print(json.dumps(dict(provenance=result["provenance"], **audit(archive["calls"][-1])),
                     allow_nan=False))
