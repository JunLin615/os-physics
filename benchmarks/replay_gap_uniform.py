"""Repeat nonlinear contact at exactly uniform temperature in the synthetic bar."""
import argparse
import inspect
import json
from math import ulp
from unittest.mock import patch

from benchmarks.replay_gap import coupon, reference, solve
from benchmarks.replay_gap_field import trace
from os_physics import solid


def experiment(offset):
    gap = 2.4e-6+offset*ulp(2.4e-6)
    model = coupon()
    model["anchors"]["right"]["stop"]["gap_m"] = gap
    native = solid._assemble
    data = dict(offset=offset, gap_hex=gap.hex(), reference=reference(gap, True))
    temperatures = []

    def uniform(*args, **kwargs):
        inputs = inspect.signature(native).bind(*args, **kwargs).arguments
        temperatures.append(inputs["delta_K"])
        inputs["delta_K"] = [10.]*len(inputs["nodes_m"])
        return native(**inputs)

    for label, assembler in (("native", native), ("uniform", uniform)):
        with patch.object(solid, "_assemble", assembler):
            try:
                result = solve(model)
            except ValueError as exc:
                if "stop equilibrium did not converge" not in str(exc):
                    raise
                data[label] = dict(unresolved=str(exc))
                continue
        row = result["anchors"]["right"]["stop_resultant"]
        data[label] = dict(compression_N=-row["normal_force_N"],
                           active_area_m2=row["active_area_m2"],
                           iterations=result["fields"]["structure"]["stop_iterations"],
                           field=trace(result, gap))
    original, = temperatures
    data["temperature_error_K"] = [float(t-10.) for t in original]
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+", default=[0, 20, 25, 35, 40, 50])
    print(json.dumps([experiment(i) for i in parser.parse_args().offsets], allow_nan=False))
