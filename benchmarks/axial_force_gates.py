"""Propagate the continuum force tube through two gates near the bath jump."""
import argparse
import json

from .axial_continuum_bound import study


def case(hz=256, rod=0):
    if type(hz) is not int or hz <= 0 or hz & (hz-1) or rod not in range(3):
        raise ValueError("use a power-of-two rate and a zero-based rod index")
    rows = []
    result = study(hz, match=True, limit=.2, adaptive=True, gap_nm=4., capture=rows)
    if result["checked_s"] < 6.5:
        raise ArithmeticError("checked prefix does not cover both shifted gates")
    # Binary knots preserve the exact time coordinates in the installed reader.
    i, j = 5*hz, 7*hz
    spans = rows[i:j]
    return dict(kind="force_gates", source=f"Synthetic three rods, 4 nm gap increment, rod {rod}, {hz} Hz",
                times_s=[k/hz for k in range(i, i+len(spans)+1)],
                force_N=[float(f[0, rod]) for f, _ in spans]+[float(spans[-1][0][1, rod])],
                error_N=[float(r) for _, r in spans],
                gates=[[5.75, 6., 1], [5.875, 6.125, -1]], shift_s=[-.25, .25])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hz", type=int, default=256)
    parser.add_argument("--rod", type=int, default=0)
    print(json.dumps(case(**vars(parser.parse_args())), allow_nan=False))
