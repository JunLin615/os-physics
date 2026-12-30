"""Predeclared P1 tail corrections at ordinary and adjacent binary64 times."""
import argparse
import json

import numpy as np

from mpmath import mp
from scipy.linalg import eigh

from os_physics.project import run
from os_physics.solid_modes import _system
from .base_probe_mesh import case
from .base_probe_ritz_time import reference

COUNT = 120
TIMES = [0., .001, .004, .006, .009, .04]
WINDOWS = [[0., .004], [.002, .008], [.008, .025]]+[
    [t, float(np.nextafter(t, 1.))] for t in (.004, .02)]


def request(reduced):
    data = case([5, 3, 2], "")
    del data["acceleration_logs"]
    data.update(source="Synthetic mixed transverse P1 holdout", times_s=TIMES,
                base_m_s2=[[0., y, z] for y, z in zip((.15, .8, -.4, 0., 0., 0.),
                                                      (0., -.2, .6, -.7, 0., 0.))])
    if reduced:
        data["count"] = COUNT
    data["relative_probes"]["side"].update(
        point_m=[.2, .073, .056], axis=[0., .8, .6], windows_s=WINDOWS,
        readout=dict(tau_s=.0035, initial_m=-65e-9), tail_correction=True)
    return data


def residues(data, point, count, digits):
    windows = data["relative_probes"]["side"]["windows_s"]
    # Freeze the installed modal inputs including binary64 damping.
    free, k, m, mass, _ = _system(**data["structure"])
    square, modes = eigh(k, m)
    square = square[:count]
    phi = np.zeros((len(mass), count))
    phi[free] = modes[:, :count]
    part = phi.T @ mass @ np.tile(np.eye(3), (len(mass)//3, 1))
    force = -np.asarray(data["base_m_s2"]) @ part.T
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    probe = data["relative_probes"]["side"]
    shape = phi.reshape(-1, 3, count)[point["vertices"]]
    projection = np.einsum("i,j,ijk->k", point["weights"], probe["axis"], shape)
    tau = probe["readout"]["tau_s"]
    result = reference(square, projection, force, data["times_s"], tau, np.ravel(windows), digits, decay=decay)
    ctx = mp.clone()
    ctx.dps = digits
    initial = ctx.mpf(probe["readout"]["initial_m"])
    for j, (a, b) in enumerate(windows):
        width = (ctx.mpf(b)-ctx.mpf(a))/tau
        result[j] += initial*ctx.exp(-ctx.mpf(a)/tau)*(-ctx.expm1(-width)/width)
    return np.asarray(result, float)


def compare(request, retained, full, digits):
    if digits < 40:
        raise ValueError("use at least 40 digits for adjacent binary64 samples")
    predictions, discrepancies = [], []
    key = None
    for reduced, count in ((True, retained), (False, full)):
        data = request(reduced)
        result = run(data, "base_history")
        points = result["relative_probes"]["side"]["candidates"]
        if len(points) != 1 or result["count"] != count:
            raise ValueError("expected unique projection and fixed count")
        point = points[0]
        if reduced:
            tail = point["truncation"]
            key = (point["vertices"], point["weights"])
        elif key != (point["vertices"], point["weights"]):
            raise ValueError("projection changed")
        prediction = np.array(point["predicted_m"])
        predictions.append(prediction)
        discrepancies.append((prediction-residues(data, point, count, digits)).tolist())
    delta = predictions[1]-predictions[0]
    reports = {}
    for name, prefix in (("affine", ""), ("lag", "lag_"), ("decay", "decay_"),
                         ("envelope", "envelope_"), ("coherent", "coherent_")):
        center = np.array(tail[prefix+"correction_m"])
        bound = np.array(tail[prefix+"remainder_m"])
        reports[name] = dict(correction_m=center.tolist(), remainder_m=bound.tolist(),
                             residual_m=(delta-center).tolist(),
                             covered=(abs(delta-center) <= bound).tolist(),
                             sign_resolved=(abs(center) > bound).tolist())
    return dict(counts=[retained, full], windows_s=data["relative_probes"]["side"]["windows_s"], digits=digits,
                prediction_minus_residues_m=discrepancies,
                full_minus_reduced_m=delta.tolist(), **reports)


def study(digits=60):
    return compare(request, COUNT, 180, digits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["reduced", "full"])
    parser.add_argument("--digits", type=int, default=60)
    args = parser.parse_args()
    try:
        result = request(args.emit == "reduced") if args.emit else study(args.digits)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        result = dict(unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
