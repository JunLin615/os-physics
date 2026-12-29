"""Fixed geometry and uniform compliant root, all discretizations."""
import argparse
import json

from os_physics import solve
if __package__:
    from .face_drive import integrated
else:
    from face_drive import integrated


def case(n, order):
    base = integrated(n, [500], 0.)
    model = base["structure"]
    model["fixed"] = [d for d in model["fixed"] if d % 3 != 2]
    faces = [f["nodes"] for f in base["face_springs"]]
    patch = dict(faces=faces, normal_N_m3=0., tangent_N_m3=9.e7/(.03*.02))
    return dict(kind="solid_modes", order=order, modes=3, foundations=[patch], **model)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.n, 2)))
    else:
        from shutter_reference import responses
        row = dict(n=args.n)
        for order in (1, 2):
            data = solve(case(args.n, order))
            row[f"P{order}_Hz"] = data["frequency_Hz"]
        row["Q2_Hz"] = next(responses(args.n, [500], 9e7, modes=3))[0].tolist()
        print(json.dumps(row))
