"""Expose the role of one high-amplitude interval in a support recording."""
import argparse
import json

from os_physics import solve
if __package__:
    from .support_record import case
else:
    from support_record import case


def burst(overlap):
    model = case()
    record = model["cross_spectrum"]["record"]
    record.update(segment_influence=True, overlap_samples=overlap)
    for trace in record["displacement_m"].values():
        trace[64:128] = [4*x for x in trace[64:128]]
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(burst(0)))
    else:
        for overlap in (0, 32):
            print(json.dumps(solve(burst(overlap))["segment_influence"]))
