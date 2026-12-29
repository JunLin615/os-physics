"""Compare directional differences with two continuous ODE integrators."""
import numpy as np

from cooled_pads import case
from passive_events import reference
from os_physics import solve


def sampled(n, reverse):
    fb = solve(case(n, reverse))["thermal_feedback"]
    if fb["status"] != "converged":
        raise ArithmeticError("unresolved thermal replay")
    result = fb["replay"]
    events = result["contact_events"]
    if [(e["point"], e["transition"]) for e in events] != [(0,"release"), (1,"engage")]:
        raise ArithmeticError("unexpected contact sequence")
    heat = sum(sum(r["coolant_J"][0]) for r in result["thermal"]["intervals"])
    return np.array([events[0]["time_s"], events[1]["time_s"],
                     result["energy"]["total"]["dissipation_J"], heat])


if __name__ == "__main__":
    exact = []
    print("release_s engagement_s friction_J coolant_J")
    for order in [(0,1), (1,0)]:
        values = reference(coolant=order)
        other = reference(.02, coolant=order, method="Radau")
        np.testing.assert_allclose(values, other, atol=2e-12, rtol=1e-10)
        exact.append(values[[0,1,2,6]])
        print(order, *exact[-1])
    delta = exact[1]-exact[0]
    print("reverse minus forward", *delta)
    print("steps/s differential error: release_us engagement_us friction_uJ coolant_uJ")
    for n in [2,4,8,16,32]:
        print(n, *((sampled(n, True)-sampled(n, False)-delta)*1e6))
