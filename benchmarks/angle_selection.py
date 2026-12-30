"""Compare exogenous loss and threshold censoring on a phase ensemble."""
import json
from math import cos, pi

from os_physics.angle_stability import solve


def ensemble():
    output = {}
    for mode in ("complete", "fixed", "threshold"):
        rows = []
        for offset in range(8):
            x = [1e-6*cos(pi*((i+offset) % 8)/4) for i in range(16)]
            for i, value in enumerate(x):
                if (mode == "fixed" and i % 4 == 0) or (mode == "threshold" and abs(value) > .9e-6):
                    x[i] = None
            rows.append(solve(source="Synthetic phase ensemble", sample_rate_Hz=8,
                              angles_rad={"angle": x}, average_counts=[1],
                              stationary={"angle": dict(white_rad2=0, lines=[[1, .5e-12]])}
                              )["averages"][0])
        output[mode] = dict(pairs=[r["pairs"] for r in rows],
                            pooled_rad2=sum(r["pairs"]*r["allan_covariance_rad2"][0][0]
                                            for r in rows)/sum(r["pairs"] for r in rows),
                            stationary_rad2=rows[0]["fixed_mask_gaussian"][0]["expected_variance_rad2"])
    return output


if __name__ == "__main__":
    print(json.dumps(ensemble(), allow_nan=False))
