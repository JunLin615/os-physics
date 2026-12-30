"""Closed-form motion and filter controls for two synthetic tetrahedron records."""
import argparse
import json

import mpmath as mp

from benchmarks.base_gauges import request
from benchmarks.replay_studies import ROOT
from os_physics.project import run


def axial(times, acceleration, damping):
    """Unit P1 tetrahedron with only its top vertex free, from rest."""
    # Consistent mass 20 kg, axial stiffness 240 kN/m, base load -50 a.
    x = v = mp.mpf(0)
    points = [(x, v)]
    decay = damping/2
    w = mp.sqrt(12000-decay**2)
    for i in range(len(times)-1):
        dt = times[i+1]-times[i]
        slope = -mp.mpf("2.5")*(acceleration[i+1]-acceleration[i])/dt/12000
        offset = (-mp.mpf("2.5")*acceleration[i]-damping*slope)/12000
        a = x-offset
        b = (v-slope+decay*a)/w
        c, s = mp.cos(w*dt), mp.sin(w*dt)
        z = mp.exp(-decay*dt)
        x = offset+slope*dt+z*(a*c+b*s)
        v = slope+z*((b*w-decay*a)*c-(a*w+decay*b)*s)
        points.append((x, v))
    return points


def sampled(times, values, t, tau):
    """Causal first-order response to a linear interpolant."""
    y = values[0]
    for i, start in enumerate(times[:-1]):
        dt = min(t, times[i+1])-start
        slope = (values[i+1]-values[i])/(times[i+1]-start)
        offset = values[i]-tau*slope
        y = offset+slope*dt+(y-offset)*mp.exp(-dt/tau)
        if t <= times[i+1]:
            return y
    raise ValueError("sample after last knot")


def audit(steps=32, digits=60):
    pulse = json.loads((ROOT/"studies/base_pulse.json").read_text())
    response = run(pulse, "base_history")
    case = request(steps)
    gauges = run(case, "base_gauges")
    indicated = gauges["pairs"]["axial"]["sampled"]["indicated_strain"]
    with mp.workdps(digits):
        damping = mp.mpf(pulse["mass_per_s"])+12000*mp.mpf(pulse["stiffness_s"])
        path = axial(list(map(mp.mpf, pulse["times_s"])),
                     [mp.mpf(a[2]) for a in pulse["base_m_s2"]], damping)
        energy = [120000*x*x for x, v in path]
        kinetic = [10*v*v for x, v in path]
        times = list(map(mp.mpf, case["times_s"]))
        values = [x for x, _ in axial(times, [1]*len(times), mp.mpf(0))]
        freq = mp.sqrt(12000)
        def difference(interpolate):
            result = 0
            for name, sign in (("xz", -1), ("yz", 1)):
                gauge = case["gauges"][name]
                tau = mp.mpf(gauge["readout"]["tau_s"])
                def reading(t):
                    if interpolate:
                        return sampled(times, values, t, tau)
                    # Exact filter of (cos(w t)-1)/4800 with zero initial value.
                    z = freq*tau
                    return ((mp.cos(freq*t)+z*mp.sin(freq*t)+z*z*mp.exp(-t/tau))
                            /(1+z*z)-1)/4800
                grid = gauge["sample_times_s"]
                result += sign*sum(reading(mp.mpf(t)) for t in grid)/len(grid)
            return result
        linear = difference(True)
        continuous = difference(False)
        def errors(key, reference):
            return [float(x-y) for x, y in zip(response[key], reference)]
        return dict(steps=steps, strain_J_1=mp.nstr(energy[1], digits),
                    strain_errors_J=errors("strain_J", energy),
                    kinetic_errors_J=errors("relative_kinetic_J", kinetic),
                    indicated=indicated, linear=mp.nstr(linear, digits),
                    continuous=mp.nstr(continuous, digits),
                    arithmetic_error=float(indicated-linear),
                    interpolation_error=float(linear-continuous))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=32)
    print(json.dumps(audit(parser.parse_args().steps), allow_nan=False))
