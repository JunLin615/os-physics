"""Independent clock-induced initial-state bias for short synthetic shear records."""
import argparse
import json

from mpmath import mp

from benchmarks.window_local import inputs, reference, solve


def study(scale=1., bits=53, *, cutoff=None, varying=False):
    data = inputs(scale, bits)
    for params in data["parameter_cases"].values():
        if cutoff is not None:
            params["lowpass_Hz"] = cutoff
        if varying:
            params["exposure_windows_s"] = [
                [a, b-(b-a)*(.25 if i % 2 else .125)]
                for i, (a, b) in enumerate(data["ringdown"]["windows_s"])]
    ctx = mp.clone()
    ctx.dps = 80
    ref = reference(data, ctx, bias=True)
    result = dict(scale=scale, cutoff_Hz=cutoff, varying=varying, bits=bits, reference_gain=ref)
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
    parser.add_argument("--cutoff", type=float)
    parser.add_argument("--varying", action="store_true")
    args = parser.parse_args()
    for scale in args.scale:
        print(json.dumps(study(scale, cutoff=args.cutoff, varying=args.varying), allow_nan=False))
