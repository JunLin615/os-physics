"""Warm fixture near a synthetic tilt limit, from open and compressed starts."""
import argparse
import json

from .fixture_hex import Fixture


def compare(plane=1, layers=2, order=8, gap_nm=17.21, top_K=300.1):
    fixture = Fixture(plane, layers, order)
    rows = []
    for seed in (None, 0., -gap_nm, -40.):
        row = dict(start_nm=seed)
        try:
            out = fixture.solve(gap_nm, top_K=top_K, start_nm=seed, tangent=True)
            row.update(tilt_nrad=1e9*out["tilt_rad"], force_mN=1e3*out["compression_N"],
                       **{k: out[k] for k in ("mismatch_nm", "nearest_switch_nm", "jacobian_condition",
                                             "gap_nrad_per_nm", "top_nrad_per_K")})
        except ArithmeticError as exc:
            row["unresolved"] = str(exc)
        rows.append(row)
    return dict(**fixture.settings, top_K=top_K, gap_nm=gap_nm, trials=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--order", type=int, default=8)
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
