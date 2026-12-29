"""Synthetic joint efficiency and wall deposition with withheld temperatures."""
import argparse
import json

import numpy as np

from .tank_zero import request
from os_physics.tank_scale import solve


def case(knots=2, separate=False):
    data, truth = request(off=True)
    basis = np.column_stack([np.interp(np.arange(16), np.linspace(0, 15, knots), row)
                             for row in np.eye(knots)])
    weights = []
    for i, run in enumerate(data["training"] + [data["holdout"]]):
        run.pop("wall_share")
        pad = (0, knots) if i < 2 else (knots, 0)
        weights.append(np.pad(basis, ((0, 0), pad) if separate else 0).tolist())
    data["efficiency_fit"]["wall_weights"] = weights
    data["bounds"].update({f"share_{j}": [.03, .23] for j in range(len(weights[0][0]))})
    return data, truth


def compare():
    for knots, separate in [(1, False), (2, False), (2, True)]:
        data, truth = case(knots, separate)
        fit = solve(**data)
        row = dict(knots=knots, separate=separate, rank=fit["rank"], status=fit["status"],
                   parameters=len(fit["parameter_order"]), chi_square=fit["chi_square"])
        if fit["status"] == "fitted":
            heat = fit["holdout"]["heat"]
            row.update(error_J=heat["total_exported_J"]-truth,
                       std_J=heat["export_loss_covariance_J2"][0][0]**.5,
                       share=fit["wall_share"][-1][::15], share_std=fit["wall_share_std"][-1][::15])
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    print(json.dumps(case()[0] if parser.parse_args().emit else list(compare()), allow_nan=False, indent=2))
