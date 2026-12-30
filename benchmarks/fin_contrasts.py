"""Measured rod repeatability of every adjacent temperature drop. Post-score only."""
import argparse
import json
from pathlib import Path

import numpy as np

from .fin_repeat import records, shared


def contrasts(t, a, b, fields):
    if a.shape != (len(t), 6) or b.shape != a.shape or any(y.shape != a.shape for y in fields.values()):
        raise ValueError("expected two six-site histories and matching predictions")
    # Start-to-end drops are positive for hotter near sites. No division by
    # separation: these are differences of indicated temperatures in K.
    def drop(y):
        return y[:, :-1]-y[:, 1:]

    def center(y):
        return y-y.mean(axis=1, keepdims=True)

    def compare(op):
        return shared(op(a), op(b), {k: op(y) for k, y in fields.items()})

    out = dict(adjacent=compare(drop), centered=compare(center))
    common = (a+b)/2
    pairs = [(i, j) for i in range(6) for j in range(i+1, 6)]
    # Independent check of the projection, using all fifteen pairs.
    for name, values in fields.items():
        residual = values-common
        mean_pair_square = np.mean([(residual[:, i]-residual[:, j])**2 for i, j in pairs])
        from_pairs = float(np.sqrt(5*mean_pair_square/12))
        row = out["centered"]["models"][name]
        row["midpoint_from_pairs_K"] = from_pairs
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    print(json.dumps(contrasts(*records(**vars(parser.parse_args()))[:4]), allow_nan=False))
