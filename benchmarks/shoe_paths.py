"""Continue both contacting roots of a synthetic gradient step through a second step."""
import json

from scipy.optimize import brentq

from .shoe_folds import balance, coupon
from .shoe_tree import _advance, FAILURES


def study():
    first = balance()
    turn = brentq(lambda t: first(t)["derivative_s_K"], 12., 17.)
    dt = first(turn)["dt_s"]+1e-5
    branches = []
    for lo, hi in ((12., turn), (turn, 17.)):
        initial = brentq(lambda t: first(t)["dt_s"]-dt, lo, hi)
        follow = balance(initial)
        row = dict(first=first(initial), continuations=[])
        branches.append(row)
        for h in (.05, .1, .2):
            trial = dict(dt_s=h)
            row["continuations"].append(trial)
            try:
                end = brentq(lambda t: follow(t)["dt_s"]-h, initial, 17.)
                expected = follow(end)
                trial["expected"] = expected
                trial["residual_J"] = expected["stored_J"]-h*expected["net_W"]
                exact = [300., 300.+initial]*4
                result, _ = _advance(coupon(), exact, h, 320., 0.)
                trial.update(restart=result, difference_K=result["temperature_K"][1]-300.-end)
            except FAILURES as exc:
                trial["unresolved"] = str(exc)
    return dict(first_dt_s=dt, detached_K=[300.,300.], branches=branches)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
