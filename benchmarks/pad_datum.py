"""A biased displacement reference can mimic a changed pad preload."""
import json

from .pad_bias import infer, synthetic


def study(datum_m=12e-9, zero_N=12.):
    force, motion, check = synthetic(zero_N, datum_m)
    position = (datum_m, 2e-9)
    tare = (zero_N, 1.)
    for name, options in (("ignored", {}), ("free", dict(fit_datum=True)),
                          ("motion", dict(fit_datum=True, reference_m=position)),
                          ("force", dict(fit_datum=True, tare_N=tare)),
                          ("both", dict(fit_datum=True, reference_m=position, tare_N=tare))):
        result = infer(force, motion, **options)
        if "estimates" in result:
            result["error_N"] = result["estimates"]["true_N"]-check
        yield dict(scenario=name, holdout_N=check, **result)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
