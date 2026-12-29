"""Isolate first-mode frequency error at fixed drive, support and shutter."""
import argparse
import json

import numpy as np

from os_physics import solve
if __package__:
    from .face_drive import integrated
    from .drive_holdout import angles, probes, LAG
else:
    from face_drive import integrated
    from drive_holdout import angles, probes, LAG


def model(n, hz, grade):
    data = integrated(n, hz, grade)
    s = data["structure"]
    mesh = solve(dict(kind="mesh", shape=[8*n, 2*n, 2*n], size_m=[.12, .03, .02],
                      frame=s["frame"], mirror_axes="y"))
    np.testing.assert_array_equal(s["nodes_m"], mesh["nodes_m"])
    s["tetrahedra"] = mesh["tetrahedra"]
    data["face_springs"] = [
        dict(nodes=f, axis=2, stiffness_N_m3=[
            9e7/(.03*.02)*(1+grade*(2*s["nodes_m"][i][1]/.03-1)) for i in f])
        for f in mesh["faces"]["x-"]]
    return data


def compare(n, hz, grade):
    if __package__:
        from .shutter_reference import responses
    else:
        from shutter_reference import responses
    data = model(n, hz, grade)
    rows = solve(data)["samples"]
    windows = data["exposure"]["windows_s"]

    def results(**kwargs):
        return list(responses(n, hz, 9e7, grade=grade, **kwargs))

    q2 = results()
    target = float(q2[0][0][0])
    for name, kwargs in (("P1", dict(tet=data["structure"])), ("Q1", dict(linear=True))):
        direct = results(**kwargs)
        tuned = results(**kwargs, retune_Hz=target)
        for row, (spec, raw), (_, shifted), (_, ref) in zip(rows, direct, tuned, q2, strict=True):
            f = row["frequency_Hz"]
            z = np.array([raw, shifted, ref])*np.exp(-2j*np.pi*f*LAG)
            a, b, c = [float(angles(f, pair, windows)[0]) for pair in z]
            if name == "P1":
                np.testing.assert_allclose(spec[0], row["audit"]["natural_Hz"][0], rtol=1e-8)
                np.testing.assert_allclose(z[0], probes(row), rtol=1e-8, atol=1e-15)
                np.testing.assert_allclose(a, row["exposures"][0]["reading_rad"], atol=1e-13)
            yield dict(n=n, grade=grade, element=name, drive_Hz=f, first_Hz=float(spec[0]),
                       target_Hz=target, direct_rad=a, retuned_rad=b, q2_rad=c,
                       frequency_rad=a-b, remaining_rad=b-c,
                       frequency_probe_m=abs(z[0]-z[1]).tolist(),
                       remaining_probe_m=abs(z[1]-z[2]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--grade", type=float, default=.9)
    parser.add_argument("--hz", type=float, nargs="+", default=[500, 1200])
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.n < 1 or not np.all(np.isfinite(args.hz)) or min(args.hz) <= 0:
        parser.error("require positive mesh count and positive finite frequencies")
    if args.emit:
        print(json.dumps(model(args.n, args.hz, args.grade), allow_nan=False))
    else:
        for result in compare(args.n, args.hz, args.grade):
            print(json.dumps(result, allow_nan=False), flush=True)
