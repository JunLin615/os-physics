"""Near-degenerate mode observability under finite exposure and free decay."""
import argparse
import json

from os_physics.modal_design import solve
if __package__:
    from .array_layouts import design
else:
    from array_layouts import design


def timed(step, duration):
    study = design()
    windows = [[i*step, i*step+duration] for i in range(16)]
    study["ringdown"] = dict(windows_s=windows, damping_ratio=.01)
    return study


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(timed(.016, .001)))
    else:
        for step, duration in ((.002, .001), (.016, .001), (.016, 1/69)):
            result = solve(**timed(step, duration))
            for name in ("center", "tip"):
                row = result["layouts"][name]
                print(json.dumps(dict(step_s=step, duration_s=duration, layout=name,
                                      rank=row["rank"], noise=row["noise_rms_m_sqrt_kg"],
                                      leakage=row["leakage_gain"])))
