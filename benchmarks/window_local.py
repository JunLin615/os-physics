"""Independent high-precision drift and ADC check for the two shear channels."""
import argparse
import json

from mpmath import mp

from benchmarks.window_async import case, solve


def reference(data, ctx, *, bias=False):
    # Equal shear frequencies and complete two-axis observation decouple GLS.
    # Fit intercept and drift simultaneously with displacement and scaled velocity.
    w = ctx.sqrt(4000)
    gen = w*ctx.matrix([[0, 1], [-1, -ctx.mpf(".04")]])
    windows = [[ctx.mpf(x) for x in pair] for pair in data["ringdown"]["windows_s"]]
    design = []
    for a, b in windows:
        mean = gen**-1*(ctx.expm(gen*b)-ctx.expm(gen*a))/(b-a)
        design.append([mean[0, 0], mean[0, 1], 1, (a+b)/2])
    x = ctx.matrix(design)
    dual = x.T*ctx.matrix(data["window_correlation"])**-1
    estimator = ctx.sqrt(20)*((dual*x)**-1*dual)[:2, :]
    results = {}
    for label, params in data["parameter_cases"].items():
        variance = 0
        gains = []
        for axis, sigma in params["sample_std_m"].items():
            clock = params["sample_times_s"]
            t = list(map(ctx.mpf, clock[axis] if isinstance(clock, dict) else clock))
            average = ctx.matrix(len(windows), len(t))
            exposures = params.get("exposure_windows_s", windows)
            for i, pair in enumerate(exposures):
                a, b = map(ctx.mpf, pair)
                for j, (l, r) in enumerate(zip(t, t[1:])):
                    lo, hi = max(l, a), min(r, b)
                    if lo < hi:
                        mass = (hi-lo)/(b-a)
                        right = mass*((lo+hi)/2-l)/(r-l)
                        average[i, j] += mass-right
                        average[i, j+1] += right
            if bias:
                # Mean over symmetric two-point local jitter. Correlation
                # affects covariance, not the first moment of this linear fit.
                shift = ctx.mpf(params["sample_skew_s"][axis])
                jitter = ctx.mpf(params["channel_jitter_s"][axis])
                if "lowpass_Hz" in params:
                    rate = 2*ctx.pi*params["lowpass_Hz"]
                    # Third state starts at the initial displacement.
                    system = ctx.matrix(3)
                    system[:2, :2] = gen
                    system[2, 0], system[2, 2] = rate, -rate
                    initial = ctx.matrix([[1, 0], [0, 1], [1, 0]])
                    output = 2
                else:
                    system, initial, output = gen, ctx.eye(2), 0
                start = (ctx.expm(system*(shift-jitter))+ctx.expm(system*(shift+jitter)))/2
                values = ctx.matrix([(start*ctx.expm(system*v)*initial)[output, :].tolist()[0]
                                     for v in t])
                fitted = estimator*(average*values-x[:, :2])/ctx.sqrt(20)
                gains.append(float(ctx.svd(fitted, compute_uv=False)[0]))
            else:
                variance += ctx.norm(sigma*estimator*average)**2
        results[label] = max(gains) if bias else float(ctx.sqrt(variance))
    return results


def inputs(scale, bits):
    if not 0 < scale <= 1 or not 6 <= bits <= 53:
        raise ValueError("use 0 < scale <= 1 and 6 to 53 bits")
    data = case(bits)
    data.pop("readings_m")
    data["fit_baseline"] = "linear"
    data["ringdown"]["windows_s"] = [[scale*t for t in pair]
                                      for pair in data["ringdown"]["windows_s"]]
    for params in data["parameter_cases"].values():
        clock = params["sample_times_s"]
        if isinstance(clock, dict):
            params["sample_times_s"] = {name: [scale*t for t in times] for name, times in clock.items()}
        else:
            params["sample_times_s"] = [scale*t for t in clock]
        for key in ("sample_skew_s", "channel_jitter_s"):
            params[key] = {name: scale*t for name, t in params[key].items()}
    return data


def study(scale=1., bits=53):
    data = inputs(scale, bits)
    ctx = mp.clone()
    ctx.dps = 80
    ref = reference(data, ctx)
    result = dict(scale=scale, bits=bits, reference_m_sqrt_kg=ref)
    try:
        row = solve(**data)["layouts"]["pair"]
        result.update(rank=row["rank"], singular_values=row["whitened_singular_values"])
        if row["nullity"]:
            return dict(result, unresolved="rank loss")
        computed = {label: row["parameter_bias"][label]["adc_rms_m_sqrt_kg"] for label in ref}
        result.update(computed_m_sqrt_kg=computed,
                      relative_error={k: computed[k]/v-1 for k, v in ref.items()})
    except (ValueError, ArithmeticError) as exc:
        result.update(unresolved=str(exc))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", nargs="+", type=float, default=[1., .01, .0001, 1e-6])
    args = parser.parse_args()
    for scale in args.scale:
        print(json.dumps(study(scale), allow_nan=False))
