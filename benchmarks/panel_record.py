"""Generate the installed two-reading inversion with a third synthetic holdout."""
import json

from .panel_inverse import readings


def case():
    reference = readings(64, 16, .1, .05)
    pure = [readings(32, 8, *s) for s in ((0., 0.), (1., 0.), (0., 1.))]
    return dict(source="synthetic edge half, 32x8 responses vs 64x16 rises, 10% direct, 5% rejected",
                responses_K={key: [row[key] for row in pure] for key in reference},
                observations_K={key: [reference[key]-.00025, reference[key]+.00025]
                                for key in ("switch", "final")})


if __name__ == "__main__":
    print(json.dumps(case(), allow_nan=False, indent=2))
