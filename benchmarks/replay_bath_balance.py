"""Resolve tiny differences against the nominal synthetic axial coupon."""
import argparse
import json
from pathlib import Path

from mpmath import mp

from benchmarks.stop_bath import case, heating
from os_physics.stop_bath import solve


def balance(data, row):
    """Split returned compression error by substitution at the actual trial load."""
    hot = data == heating(data["bracket_N"])
    if not hot and data != case():
        raise ValueError("requires the nominal cold or hot coupon")
    ctx = mp.clone()
    ctx.dps = 60
    m = ctx.mpf
    # Nominal decimal dimensions, area, normal x component and compliance.
    nx = m(".6")
    area = m(".0001")
    stiffness = area/(1/m("5e12")+nx**2*m(".02")/m("7e10"))
    expansion = nx*m(".02")*m(".00002")/2
    gap = m("2.6e-6" if hot else "1.6e-6")
    bath = m(data["bath_K"])
    background = m(data["background_W_m2K"])
    slope = m(data["slope_W_m2K_N"])

    def end(h):
        return bath+500*(310-bath)/(500+h)

    def force(t):
        return max(m(0), stiffness*(expansion*(10+t-300)-gap))

    # Active response is a + b/(500+h). Keep the detached solution too.
    a = stiffness*(expansion*(10+bath-300)-gap)
    b = stiffness*expansion*500*(310-bath)
    c = 500+background
    disc = (c+a*slope)**2+4*b*slope
    roots = [(a*slope-c+sign*ctx.sqrt(disc))/(2*slope) for sign in (-1, 1)]
    roots = [r for r in roots if r > 0]
    if not force(end(background)):
        roots.insert(0, m(0))
    lo, hi = data["bracket_N"]
    selected = [r for r in roots if lo <= r <= hi]
    if len(selected) != 1:
        raise ValueError("isolate one nominal branch")
    root, = selected
    trial, actual, h, temp, heat = (m(row[k]) for k in
        ("trial_N", "compression_N", "h_W_m2K", "mean_temperature_K", "heat_W"))
    law = background+slope*trial
    if bool(root) != bool(force(end(law))) or bool(root) != bool(actual):
        raise ValueError("trial or computed contact differs from nominal branch")
    gain = -b*slope/((500+law)*(c+slope*root)) if root else m(0)
    parts = dict(mechanical=actual-force(temp), thermal=force(temp)-force(end(h)),
                 coefficient=force(end(h))-force(end(law)), iteration=gain*(trial-actual))
    terms = {k: v/(1-gain) for k, v in parts.items()}
    exact_h = background+slope*root
    return dict(roots_N=list(map(float, roots)), reference_N=ctx.nstr(root, 40),
                compression_error_N=float(actual-root), secant_gain=float(gain),
                contributions_N={k: float(v) for k, v in terms.items()},
                closure_N=float(actual-root-sum(terms.values())),
                end_error_at_applied_h_K=float(temp-end(h)),
                patch_balance_W=float(heat-area*h*(temp-bath)),
                heat_error_W=float(heat-area*exact_h*(end(exact_h)-bath)))


def compare(record):
    data = record["case"]
    stored = balance(data, record["fields"])
    current = balance(data, solve(**data))
    return dict(stored=stored, current=current,
                change_N={k: v-stored["contributions_N"][k]
                          for k, v in current["contributions_N"].items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(json.loads(args.record.read_text())), allow_nan=False))
