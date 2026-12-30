"""Rock the shoe about the face centre and rebalance after a mesh change."""
import json

from .shoe_strip_balance import stroke


def compare(source=1, target=2, level=0, fixed=False):
    options = dict(entry=True, ramp=True, fixed=fixed, level=level)
    prior = stroke([0., -.04e-6], source, rock_rad=[-2e-5, 2e-5], **options)
    final, = stroke([.12e-6], target, rock_rad=[-2e-5], restart=prior, **options)
    shear = final["shear"]
    before = prior[-1]["shear"]["closed_m2"]
    stay = before-shear["opened_m2"]
    return dict(source=source, target=target, level=level, fixed=fixed,
                pair_exceeded=final["pair_exceeded"], opened_m2=shear["opened_m2"],
                persistent_m2=stay, entered_m2=shear["closed_m2"]-stay,
                opening_J=shear["opening_loss_J"], closed_J=shear["loss_J"],
                final_N=final["force_N"], cap_margin_N=final["cap_margin_N"],
                peak_residual_N=max(r["residual_N"][-1] for r in prior+[final]))


if __name__ == "__main__":
    for a, b, k in ((1, 1, 0), (1, 2, 0), (2, 2, 0), (1, 2, 1)):
        print(json.dumps(compare(a, b, k), allow_nan=False))
