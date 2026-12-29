"""Evaluate output alias power when a mechanical resonance crosses Nyquist."""
import argparse
import json

from os_physics import solve
if __package__:
    from .patch_coherence import study
else:
    from patch_coherence import study


def model(cutoff):
    setup = study()
    setup["cross_spectrum"]["sampling"] = dict(sample_rate_Hz=2000., lag_samples=[-1, 0, 1],
                                              lowpass_Hz=cutoff)
    return setup


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(model([500, 800])))
    else:
        for cutoff in (None, [500, 500], [500, 800]):
            result = solve(model(cutoff))["sampling"]
            print(json.dumps(dict(cutoff=cutoff, rms=result["linear_rms_rad"],
                                  folded_rms=result["above_nyquist_rms_rad"])))
