"""Fit a late slab reading, hold out early temperature and normal motion."""
import argparse
import json

if __package__:
    from .bath_slab import reference, slab
else:
    from bath_slab import reference, slab


def case(n=2, steps=8, offset=.02):
    if steps <= 0 or steps % 4:
        raise ValueError("choose a positive multiple of four steps")
    runs = []
    for held, fo in ((False, 1.), (True, .25)):
        model = slab(n, int(steps*fo))
        model["times_s"] = [fo*t for t in model["times_s"]]
        truth = reference(fourier=fo)
        rows = [dict(path="thermal_baths/0/mean_temperature_K", value=truth["surface_K"],
                     sigma=.005, shared=dict(offset=offset))]
        if held:
            rows.append(dict(path="structure/foundation_resultants/0/mean_displacement_m/2",
                             value=truth["bottom_m"], sigma=1e-10))
        runs.append(dict(name="early" if held else "late", model=model, holdout=held,
                         bindings={f"thermal_baths/{i}/h_W_m2K":"h" for i in (0,1)},
                         observations=rows))
    return dict(source="Synthetic continuum step, assigned errors, no noise",
                initial=dict(h=2e4), experiments=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--offset", type=float, default=.02)
    args = parser.parse_args()
    print(json.dumps(case(args.layers, args.steps, args.offset)))
