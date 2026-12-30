"""Synthetic two-axis reading of the same translated aperture."""
import argparse
import json
from pathlib import Path


def request(radius_mm=None):
    path = Path(__file__).resolve().parents[1]/"studies"/"base_density_fit.json"
    data = json.loads(path.read_text())
    probe = data["relative_probes"].pop("side")
    probe.update(density_cap=5., density_subdivisions=4)
    data["relative_probes"] = dict(
        z=probe, x=dict(probe, axis=[1., 0., 0.], observed_change_m=[-33.e-9, -15460.e-9, -17401.e-9]))
    group = dict(probes=["z", "x"])
    if radius_mm is not None:
        group["centroid_radius_m"] = radius_mm*.001
    data["density_groups"] = dict(pair=group)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius-mm", type=float)
    print(json.dumps(request(parser.parse_args().radius_mm), allow_nan=False))
