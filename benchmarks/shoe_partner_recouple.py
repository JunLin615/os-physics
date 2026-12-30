"""Replay mechanical feedback with heat and contact frozen separately."""
import argparse
import json

import numpy as np

from .shoe_partner_feedback import cycle
from .shoe_partner_steps import advance
from .shoe_partner_temperature import layout


def replay(C, K, n, dt, heat, contact):
    """Integrated nodal ledger with prescribed source and conductance histories."""
    old = np.zeros_like(C)
    terms = np.zeros((4, len(C)))
    worst = 0.
    for (q, _), (_, G) in zip(heat, contact, strict=True):
        end, mean = advance(C, K, G, q, dt, old)
        ledger = np.array([q, dt*(K @ mean), dt*(G @ mean), C*(end-old)])
        terms += ledger
        defect = ledger[0]-ledger[1:].sum(axis=0)
        worst = max(worst, float(abs(defect).max()))
        old = end
    return dict(friction_J=terms[0].tolist(), conduction_out_J=terms[1].tolist(),
                exchange_out_J=terms[2].tolist(), storage_J=terms[3].tolist(),
                shoe_out_J=float(terms[2, :n].sum()), max_bin_residual_J=worst,
                end_K=old.tolist())


def separate(C, K, n, dt, cold, updated):
    """Two-by-two substitution on one time grid and material mesh."""
    cases = dict(cold=replay(C, K, n, dt, cold, cold),
                 heat=replay(C, K, n, dt, updated, cold),
                 contact=replay(C, K, n, dt, cold, updated),
                 both=replay(C, K, n, dt, updated, updated))
    a, b, c, d = [np.array(v["exchange_out_J"]) for v in cases.values()]
    changes = dict(heat=b-a, contact=c-a, interaction=(d-c)-(b-a), both=d-a)
    return dict(cases=cases, exchange_change_J={k: v.tolist() for k, v in changes.items()},
                shoe_change_J={k: float(v[:n].sum()) for k, v in changes.items()})


def study(reentry="carried", share=.8723134332533325, bins=4, order=4,
          iterations=5, tolerance_K=1e-10, tolerance_N=1e-10, require_balance=False):
    captured = {}
    banks = []
    result = cycle(reentry, share=share, bins=bins, clip_order=order, projected=True,
                   capture=captured, passes=banks, iterations=iterations, tolerance_K=tolerance_K,
                   audit=True, tolerance_N=tolerance_N, require_balance=require_balance)
    x, _, C, K, _ = layout(captured["rows"])
    passes = []
    for bank, history in zip(banks, result["history"], strict=True):
        out = separate(C, K, len(x), .001/bins, banks[0], bank)
        out["replay_difference_J"] = out["cases"]["both"]["shoe_out_J"]-history["shoe_out_J"]
        passes.append(out)
    return dict(cycle=result, passes=passes,
                balanced=result["converged"] and result["history"][-1]["updated_balanced"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reentry", choices=("reset", "carried"), default="carried")
    parser.add_argument("--share", type=float, default=.8723134332533325)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--iterations", type=int, default=5)
    parser.add_argument("--tolerance-K", type=float, default=1e-10)
    parser.add_argument("--tolerance-N", type=float, default=1e-10)
    parser.add_argument("--require-balance", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
