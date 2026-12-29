"""Independent continuous reference for examples/sliding_passive.json."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from os_physics import solve


def case(n):
    data = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
    time = np.arange(2*n+1)/n
    data.update(times_s=time.tolist(), a_m=(.001*(time[:, None]+[1, 3])).tolist(),
                closure_m=[data["closure_m"][0]]*len(time), b_m=[data["b_m"][0]]*len(time))
    return data


def reference(max_step=.05, *, coolant=None, method="DOP853"):
    # y = temperature rises on A0, A1, B0, B1, then accumulated friction
    # heat, environmental loss and thermostat extraction. B2 is fixed.
    def rhs(t, y, pad, slip):
        temp = y[:2]+300
        loss = y[:2]*[.001, .002]+.8e-4*5.670374419e-8*(temp**4-300**4)
        external = loss.sum()
        if coolant is not None:
            # The extra states hold fluid rises beside pads 0 and 1, then
            # total outlet enthalpy above the inlet, integrated over time.
            fluid = y[7:9]
            pickup = .006*(y[:2]-fluid)
            loss += pickup
            first, last = coolant
            incoming = np.zeros(2)
            incoming[last] = fluid[first]
            fluid_rate = (pickup+.005*(incoming-fluid))/.002
            external += .005*fluid[last]
        rate = ([.01, .006]-loss)/[.01, .012]
        dy = np.r_[rate, 0., 0., 0., external, 0.]
        if coolant is not None:
            dy = np.r_[dy, fluid_rate, .005*fluid[last]]
        if pad is None:
            return dy
        i = pad
        # A0 leaves before crossing a node. A1 engages after crossing B1.
        fraction = (1+t)/4 if i == 0 else (t-1)/2
        if not 0 <= fraction <= 1:
            raise ArithmeticError("unexpected sliding segment")
        shape = np.array([1-fraction, fraction])
        track = np.r_[y[2:4], 0.][i:i+2]
        flux = [.002, .003][i]*shape*(y[i]-track)
        gain = [-2e-6, 1e-6][i]
        normal = [1., -.5][i] + 1e6*gain*y[i]
        shear = .4*normal if slip else 0.
        # During slip D = F (v - F'/kt), F' = mu kn G T'.
        effective = [.01, .012][i]-temp[i]*1e6*gain**2+.7*shear*.4*gain
        dy[i] = ([.01, .006][i]-loss[i]-flux.sum()+.7*shear*.001)/effective
        dy[4] = shear*(.001-.4*gain*dy[i])
        track_power = flux+.3*shape*dy[4]
        dy[2+i] = track_power[0]/.01
        if i == 0:
            dy[3] = track_power[1]/.01
        else:
            dy[6] = track_power[1]
        return dy

    def advance(t, start, pad, slip, event, stop):
        event.terminal = True
        run = solve_ivp(lambda u, y: rhs(u, y, pad, slip), (t, stop), start,
                        method=method, rtol=2e-12, atol=1e-15, max_step=max_step, events=event)
        if run.status != 1:
            raise ArithmeticError("missing reference event")
        return run.t[-1], run.y[:, -1]

    onset, y = advance(0., np.zeros(7 if coolant is None else 10), 0, False, lambda t,y: 1000*t-.4*(1-2*y[0]), .01)
    leave, y = advance(onset, y, 0, True, lambda t,y: y[0]-.5, 1.)
    enter, y = advance(leave, y, None, False, lambda t,y: y[1]-.5, 2.)
    if enter <= 1:
        raise ArithmeticError("pad 1 has not yet crossed B1")
    _, y = advance(enter, y, 1, True, lambda t,y: t-2, 2.)
    # Independent check of the slip assumption and the integrated thermal equation.
    # The shear cap rises far more slowly than the 1000 N/s trial.
    # Integrate T G dN exactly using the end temperatures of each active interval.
    q = 300.25*2e-6+(300+(.5+y[1])/2)*1e-6*(y[1]-.5)
    stored = y[:4]@[.01,.012,.01,.01]+.002*y[7:9].sum()
    if abs(.032+q+y[4]-y[5]-y[6]-stored) > 1e-12:
        raise ArithmeticError("continuous heat balance")
    return np.r_[leave, enter, y[4], y[3]-y[2], y[5], y[6], y[9:]]


def sampled(n):
    fb = solve(case(n))["thermal_feedback"]
    if fb["status"] != "converged":
        raise ArithmeticError("sampled feedback unresolved")
    result = fb["replay"]
    durations = np.sum([row["contact_fraction"] for row in result["history"]], axis=0)/n
    temp = result["thermal"]["temperature_K"]
    ledger = result["energy"]["total"]
    return np.array([durations[0], 2-durations[1], ledger["dissipation_J"], temp[3]-temp[2],
                     ledger["environment_J"], ledger["sink_J"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    args = parser.parse_args()
    if args.emit is not None:
        if args.emit < 1:
            parser.error("positive steps per second required")
        print(json.dumps(case(args.emit)))
    else:
        ref = reference()
        np.testing.assert_allclose(ref, reference(.01), atol=1e-12, rtol=1e-10)
        print("release_s engagement_s friction_J B1-B0_K environment_J sink_J")
        print(*ref)
        print("steps/s signed errors (micro units)")
        for n in [1, 2, 4, 8, 16, 32]:
            print(n, *((sampled(n)-ref)*1e6))
