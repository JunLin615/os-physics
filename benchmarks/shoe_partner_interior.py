"""Check fixed-motion force defects at bin edges without changing later shear."""
import argparse
import json

import numpy as np

from .shoe_partner_feedback import _fixed_residuals, _motion, cycle


def _between(a, b, f):
    def mix(key, field):
        return (1-f)*np.asarray(a[key][field])+f*np.asarray(b[key][field])

    return dict(shape=a["shape"], yz_m=a["yz_m"],
                structure=dict(displacement_m=mix("structure", "displacement_m")),
                platen=dict(layers=1, face_m=mix("platen", "face_m")))


def inspect(result, captured, repair=False):
    """Replay each prefix independently. Keep all completed legs fixed."""
    bins = result["bins"]
    if not (result["require_balance"] and result["converged"] and bins and bins >= 2):
        raise ValueError("balanced saved states and at least two bins required")
    if repair and bins % 2:
        raise ValueError("midpoint correction requires even bins")
    rows, legs = captured["rows"], captured["legs"]
    if len(rows) != 3 or len(legs) != 2 or any(len(leg["bins"]) != bins for leg in legs):
        raise ValueError("a matching out-and-back history is required")
    saved = np.array([[0.]*12]+[r["shoe_K"]+r["platen_K"] for r in legs])
    samples = []
    for j, leg in enumerate(legs):
        for k, block in enumerate(leg["bins"], start=1):
            f = k/bins
            phases = [0., 1.][:j+1]+[f if not j else 1-f]
            seed = rows[:j+1]+[_between(rows[j], rows[j+1], f)]

            def evaluate(field, level=0, solve=False):
                rises = np.vstack([saved[:j+1], field])
                tol = result["tolerance_N"] if solve else np.finfo(float).max
                trial = _motion(phases, rises[:, :8], rises[:, 8:], seed, tol,
                                result["reentry"], result["alpha_per_K"], level)
                _fixed_residuals(seed[:-1] if solve else seed, trial[:-1] if solve else trial)
                end = trial[-1]
                return dict(residual_N=end["residual_N"][-1],
                            initial_N=end["residual_N"][0], iterations=end["iterations"],
                            shoe_N=end["structure"]["residual_N"], sheet_N=end["platen"]["residual_N"],
                            force_N=end["force_N"], points=end["partner"]["resident"]["points"],
                            shoe_change_m=float(abs(np.subtract(end["structure"]["displacement_m"],
                                                                seed[-1]["structure"]["displacement_m"])).max()),
                            sheet_change_m=float(abs(np.subtract(end["platen"]["face_m"],
                                                                 seed[-1]["platen"]["face_m"])).max()))

            actual = block["end_K"]
            linear = (1-f)*saved[j]+f*saved[j+1]
            sample = dict(leg=j+1, bin=k, time_s=.001*(j+f), binned=evaluate(actual),
                          linear=evaluate(linear), refined=evaluate(actual, 1),
                          temperature_change_K=float(abs(actual-linear).max()))
            if repair and 2*k == bins:
                sample["corrected"] = evaluate(actual, solve=True)
            samples.append(sample)
    return samples


def study(reentry="carried", bins=4, repair=False):
    if type(bins) is not int or bins < 2 or (repair and bins % 2):
        raise ValueError("at least two bins, even for midpoint correction")
    capture = {}
    result = cycle(reentry, share=.8723134332533325, bins=bins, clip_order=4,
                   projected=True, require_balance=True, capture=capture)
    return dict(cycle=result, samples=inspect(result, capture, repair) if result["converged"] else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reentry", choices=["carried", "reset"], default="carried")
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--repair", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
