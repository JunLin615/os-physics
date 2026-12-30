"""Hold out a short pulse on the same synthetic bead, starting cold again."""
import argparse
import json

from .panel_patch import response
from .panel_transform import invert
from os_physics.panel_partition import solve


def experiment(ny, nz, h, bead, rejected):
    f = response(ny, nz, (0., .5), contact_W_m2K=h, to_bead=bead, rejected=rejected)
    switch = invert(f, .1)
    return dict(switch=switch, final=invert(f, .2)-switch,
                short=invert(f, .02), cooling=invert(f, .04)-invert(f, .02))


def case(depths, contacts, ny=32, volume=None):
    if volume is None:
        reference = experiment(64, 16, 10000., .1, .05)
        source = "64x16"
    else:
        from .panel_volume import experiment as volume_readings
        reference = volume_readings(*volume)
        source = f"volume Q2 {volume}"
    models = {}
    for nz in depths:
        for h in contacts:
            columns = [experiment(ny, nz, h, *s) for s in ((0., 0.), (1., 0.), (0., 1.))]
            models[f"nz={nz},h={h}"] = {k: [p[k] for p in columns] for k in reference}
    intervals = {k: [v-.00025, v+.00025] for k, v in reference.items()}
    return dict(source=f"Synthetic edge half, ny={ny}, h in W/(m² K), rises vs {source}",
                models_K=models, shared_bias_K=[-.0005, .0005],
                holdouts_K={k: intervals.pop(k) for k in ("short", "cooling")},
                observations_K=intervals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, nargs="+", default=[1, 4, 8, 16])
    parser.add_argument("--contact", type=float, nargs="+", default=[9000., 10000., 11000.])
    parser.add_argument("--ny", type=int, default=32)
    parser.add_argument("--volume", type=int, nargs=3, metavar=("X", "Y", "Z"))
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    data = case(args.depth, args.contact, args.ny, args.volume)
    print(json.dumps(data if args.emit else solve(**data), allow_nan=False))
