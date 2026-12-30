"""Trace the single reduced thermal equation at the middle pressure seed."""
from fractions import Fraction as F
import json
import math
from unittest.mock import patch

from os_physics import _sparse, _stop_feedback, contact_heat
from .shoe_first_update import trace


def capture():
    local = _stop_feedback.LocalFeedback
    advance, factor = local.advance, _sparse.factor
    systems, terms = {}, {}

    def observe(name, make):
        def instrument(a, hint):
            direct = make(a, hint)
            if hint != "check local stop time step":
                return direct

            def apply(rhs):
                result = direct(rhs)
                if name in systems or len(set(result)) != 1:
                    raise ValueError("expected one uniform increment")
                systems[name] = dict(lhs=a.toarray().tolist(), rhs=rhs.tolist(),
                                     rise_K=float(result[0]))
                return result
            return apply
        return instrument

    def watch(self, *args):
        _, temp, h, _, _, cap, dt, applied, _ = args
        if dt != 1. or any(applied) or not all(temp == 300.):
            raise ValueError("expected one-second uniform coupon")
        terms["storage"] = sum(map(F, cap.tolist()))
        terms["diffusion"] = sum(map(F, h.data.tolist()))
        terms["bulk_rhs"] = -sum(map(F, (h @ temp).tolist()))
        operator = contact_heat.operator

        def observe_contact(*values):
            matrix = operator(*values)
            terms["contact"] = sum(map(F, matrix.data.tolist()))
            terms["contact_rhs"] = -sum(map(F, (matrix @ (temp-320.)).tolist()))
            return matrix

        with patch.object(contact_heat, "operator", observe_contact):
            return advance(self, *args[:-1], observe("assembled", args[-1]))

    with patch.object(local, "advance", watch), patch.object(_sparse, "factor", observe("reduced", factor)):
        record = trace()
    if len(systems["reduced"]["rhs"]) != 1 or len(systems["assembled"]["rhs"]) != 8:
        raise ValueError("unexpected heat equation size")
    return systems, record, terms


def audit():
    systems, record, terms = capture()
    p = F(record["case"]["stop_feedback"]["initial_Pa"])
    area = F(.01)**2
    conductance = F(.01)*p*area
    ref = 20*conductance/(area*F(.02)*10**6+conductance)
    predicted = float(300+ref)
    def compare(rise):
        return dict(rise_K=float(rise), difference_K=float(rise-ref),
                    absolute_K=float(300+rise),
                    ulps=(float(300+rise)-predicted)/math.ulp(predicted))

    rows = dict(analytic=compare(ref))
    denominators = dict(storage=terms["storage"]-area*F(.02)*10**6,
                        diffusion=terms["diffusion"], contact=terms["contact"]-conductance)
    numerators = dict(bulk=terms["bulk_rhs"], contact=terms["contact_rhs"]-20*conductance)
    for name in ("assembled", "reduced"):
        system = systems[name]
        lhs = sum(F(v) for r in system["lhs"] for v in r)
        rhs = sum(map(F, system["rhs"]))
        denominators[name] = lhs-(area*F(.02)*10**6+conductance)-sum(denominators.values())
        numerators[name] = rhs-20*conductance-sum(numerators.values())
        # Exact difference of ratios: (delta_rhs - ref * delta_lhs) / lhs.
        contributions = {k+"_lhs": -ref*v/lhs for k, v in denominators.items()}
        contributions.update({k+"_rhs": v/lhs for k, v in numerators.items()})
        if sum(contributions.values()) != rhs/lhs-ref:
            raise ArithmeticError("heat decomposition failed")
        rows[name] = dict(compare(rhs/lhs), lhs_W_K=float(lhs), rhs_W=float(rhs),
                          contributions_K={k: float(v) for k, v in contributions.items()})
    rows["native"] = compare(F(systems["reduced"]["rise_K"]))
    if record["temperature_K"] != [rows["native"]["absolute_K"]]*8:
        raise ValueError("temperature update not reproduced")
    return rows


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False))
