"""Two equal-area contact zones at fixed integrated conductance."""
import argparse
import json

from .panel_patch import response
from .panel_transform import invert
from .panel_volume import experiment


def compare(contrast, nz, layers):
    f = response(64, nz, (0., .5), to_bead=.1, rejected=.05, depth_contrast=contrast)
    on, short = invert(f, .1), invert(f, .02)
    cosine = dict(switch=on, final=invert(f, .2)-on, short=short, cooling=invert(f, .04)-short)
    volume = experiment(16, 40, layers, depth_contrast=contrast)
    return dict(contrast=contrast, nz=nz, layers=layers, cosine_K=cosine, volume_K=volume,
                difference_K={k: v-volume[k] for k, v in cosine.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contrast", type=float, nargs="+", default=[-.5, 0., .5])
    parser.add_argument("--nz", type=int, default=32)
    parser.add_argument("--layers", type=int, default=16)
    args = parser.parse_args()
    for c in args.contrast:
        try:
            row = compare(c, args.nz, args.layers)
        except (ValueError, ArithmeticError) as exc:
            row = dict(contrast=c, unresolved=str(exc))
        print(json.dumps(row, allow_nan=False), flush=True)
