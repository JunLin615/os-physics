"""Distinguish equal time constants from equal thermal loading."""
import argparse
import json

import numpy as np

from .panel_robin import registered
from os_physics.project import run


def request(n, h, lead, shield=False, sink=None, wire=0.):
    data = registered(n, 1000., .005, .45)
    data["pulse"]["loaded_probe"] = dict(contact_W_m2K=h, lead_W_K=lead, exclude_bath=shield,
                                         capacity_J_K=.005*(4e-5*h+lead))
    if sink is not None:
        data["fixed_K"] = {}
        data["pulse"]["sink"] = dict(group="mount", h_W_m2K=sink)
    if wire:
        data["pulse"]["loaded_probe"]["wire_J_K"] = wire
    return data


def compare(n, h, lead=0., shield=False, sink=None, wire=0.):
    result = run(request(n, h, lead, shield, sink, wire), "import_loads")
    row = dict(shield=shield, n=n, contact_W_m2K=h, lead_W_K=lead)
    if sink is not None or wire:
        row.update(sink_W_m2K=sink, wire_J_K=wire)
    for name, series in result["loaded"].items():
        before = result["continuous"][name]["observation"]
        after = series["observation"]
        def duration(obs):
            return np.sum([r["alarm"]["duration_s"] for r in obs], axis=0).tolist()
        row[name] = dict(passive_s=duration([r["probe"] for r in before]),
                         loaded_s=duration(after), contact_J=[r["contact_J"] for r in after],
                         max_balance_J=max(abs(r["residual_J"]) for r in after),
                         surface_mean_change_K=[a["surface_mean_K"]-b["mean_K"]
                                                for a, b in zip(after, before)])
        if wire:
            row[name].update(max_wire_balance_J=max(abs(r["wire_residual_J"]) for r in after),
                             wire_bath_J=[r["wire_bath_J"] for r in after])
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[4, 8])
    parser.add_argument("--h", type=float, nargs="+", default=[1000., 10000.])
    parser.add_argument("--lead", type=float, default=0.)
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--shield", action="store_true")
    parser.add_argument("--sink", type=float)
    parser.add_argument("--wire", type=float, default=0.)
    args = parser.parse_args()
    for n in args.divisions:
        for h in args.h:
            print(json.dumps((request if args.emit else compare)(n, h, args.lead, args.shield, args.sink, args.wire), allow_nan=False),
                  flush=True)
