"""Reuse the two recorded ray energies with different thermal time constants."""
import json
import sys

from os_physics.pulse_pair import asymmetric_pair


def compare(events, exposure_s=None):
    s, = events["segments"]
    if any(events["initial_rise_K"]) or any(any(row[2:]) for row in s["impulses_J"]):
        raise ValueError("expected two illuminated nodes, initially cold")
    inputs = {key: s[key] for key in ("duration_s", "offsets_s", "support_s", "max_rate_per_s")}
    for bath in ([.004, .008], [.004, .004], [.004, .012]):
        for shared in (False, True):
            result = asymmetric_pair([.002, .004], bath, .002, shared=shared,
                                     exposure_s=exposure_s, impulses_J=[row[:2] for row in s["impulses_J"]], **inputs)
            yield dict(bath_W_K=bath, shared=shared, **result)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--exposure-s", nargs=2, type=float)
    for row in compare(json.load(sys.stdin), parser.parse_args().exposure_s):
        print(json.dumps(row, allow_nan=False))
