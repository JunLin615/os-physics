"""Conservative temperature prolongation and material replay in the same step."""
import json

from .shoe_strip_balance import stroke


def compare(source=1, target=2, level=0):
    options = dict(entry=True, ramp=True, level=level, exchange_order=4, tolerance_K=1e-16)
    prior = stroke([.16e-6, .12e-6], source, rock_rad=[-2e-5, 2e-5],
                   durations_s=[.001]*2, **options)
    final, = stroke([.28e-6], target, rock_rad=[-2e-5], restart=prior,
                    durations_s=[.001], **options)
    rows = prior+[final]
    return dict(source=source, target=target, level=level,
                pair_exceeded=final["pair_exceeded"], peak_K=max(final["rise_K"]),
                remap_defect_J=final["remap_defect_J"], final_N=final["force_N"],
                return_J=final["input_J"], bath_J=final["bath_J"],
                energy_J=final["energy_J"],
                history_defect_J=sum(r["input_J"]-r["bath_J"] for r in rows)-final["energy_J"],
                peak_residual_N=max(r["residual_N"][-1] for r in rows))


if __name__ == "__main__":
    for n, m in ((1, 1), (1, 2), (2, 2)):
        print(json.dumps(compare(n, m), allow_nan=False))
