"""One calibrated axial meter applied to several fixed synthetic sections."""
import argparse
import json

from os_physics import solve
from .layer_sections import case


def meter(axial=2, transverse=1, heated=False, center=83.5):
    model = case(axial, transverse, heated)
    sections = {k: model["stress_sections"][k] for k in ("clamp+", "center-", "full-")}
    return dict(model, stress_sections=sections, section_meter=dict(
        source="Synthetic axial transducer", axis="x", gain=[.98, 1.02], zero_N=[-10, 10],
        model_error_N={key: .01 for key in sections},
        observations={"clamp+": dict(value_N=4, error_N=.1),
                      "center-": dict(value_N=center, error_N=.1)}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=float)
    parser.add_argument("--shared", action="store_true")
    args = parser.parse_args()
    if args.shared and args.emit is None:
        parser.error("--shared requires --emit")
    if args.emit is not None:
        data = meter(center=args.emit)
        if args.shared:
            data["section_meter"]["shared_mode_N"] = {"clamp+": 4, "center-": -4, "full-": 0}
        print(json.dumps(data, allow_nan=False))
    else:
        for hot in (False, True):
            for a, t in ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2)):
                for center in (83.5, 91.5):
                    report = solve(meter(a, t, hot, center))["mechanics"]["section_meter"]
                    print(json.dumps(dict(shape=[a, t, t], heated=hot, center_N=center,
                                          meter=report), allow_nan=False), flush=True)
                if not hot:
                    break
