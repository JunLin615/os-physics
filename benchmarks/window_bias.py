"""Independent clock-induced initial-state bias for short synthetic shear records."""
import argparse
import json

from mpmath import mp

from benchmarks.window_local import inputs, reference, solve


def study(scale=1., bits=53):
    data = inputs(scale, bits)
    ctx = mp.clone()
    ctx.dps = 80
    ref = reference(data, ctx, bias=True)
    result = dict(scale=scale, bits=bits, reference_gain=ref)
    try:
        row = solve(**data)["layouts"]["pair"]
        result.update(rank=row["rank"], singular_values=row["whitened_singular_values"])
        if row["nullity"]:
            return dict(result, unresolved="rank loss")
        gain = {key: row["parameter_bias"][key]["initial_bias_gain"] for key in ref}
        result.update(computed_gain=gain, relative_error={k: gain[k]/v-1 for k, v in ref.items()})
    except (ValueError, ArithmeticError) as exc:
        result.update(unresolved=str(exc))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", nargs="+", type=float, default=[1., .01, .0001, 1e-6])
    args = parser.parse_args()
    for scale in args.scale:
        print(json.dumps(study(scale), allow_nan=False))
