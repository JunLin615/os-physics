"""Isolate clamp-normal resolution at fixed transverse aperture."""
import json
from .layer_paired_work import fields, loads, paired


def study(splits, hot=True):
    x, faces, solid = fields(6, 8, hot, clamp_splits=splits)
    for row in paired(6+splits, 8, x, faces, *loads(x, faces, solid)):
        yield dict(row, splits=splits, heated=hot, first_m=float(x[x[:, 0] > 0, 0].min()))


if __name__ == "__main__":
    for level in (0, 1, 2, 3):
        for result in study(level):
            print(json.dumps(result, default=str, allow_nan=False), flush=True)
