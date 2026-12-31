"""Symmetric pumped fill. Compare the chamber stepping to a continuous ODE."""
from scipy.integrate import solve_ivp

from os_physics import examples, lens_cooling


def case(steps):
    job = examples.load("analysis/chamber_loop")
    job["network"]["times_s"] = [i/steps for i in range(steps+1)]
    c = job["cooling"]
    del c["branches"][0]["pump"]
    s = c["sealed"]
    s["tanks"]["warm"]["base_m"] = 0.
    for tank in s["tanks"].values():
        tank["layers_K"] = [300.]
    s.update(gamma=1.4,trapped_lines=[dict(capacity_m3=1.e-4,elevation_m=.1,
        gas_K=300.,gas_Pa=1.e5,gas_bath_K=310.,gas_bath_W_K=.03,
        legs=[dict(port=port,liquid_m3=3.e-5,reserve_m3=5.e-6,temperature_K=300.,
                   resistance_Pa_s_m3=4.e8,pump=dict(head_Pa=5000.,curve_Pa_s2_m6=0.))
              for port in ("low","high")])])
    return job


def derivative(time, y):
    # Equal levels give zero through-flow. Each tank expands adiabatically.
    stroke,t,work,heat = y
    pressure = 1.e5*(.001/(.001+stroke))**1.4
    pocket = (4/300)*t/(4.e-5-2*stroke)
    q = (pressure-1.e4*stroke/.01+5000-pocket)/4.e8
    power = 2*q*pocket
    bath = .03*(310-t)
    return [q,(power+bath)/((4/300)/.4),power,bath]


if __name__=="__main__":
    ref = solve_ivp(derivative,(0,1),[0,300,0,0],method="DOP853",
                    rtol=1e-11,atol=[1.e-18,1.e-10,1.e-12,1.e-12])
    if not ref.success:
        raise RuntimeError(ref.message)
    print("steps, stroke_m3, pocket_K, gas_work_in_J, gas_bath_in_J")
    print("continuous",*ref.y[:,-1])
    for n in (1,2,4,8):
        result = lens_cooling.thermal_loop(**case(n))
        lines = [step["cooling"]["sealed"]["trapped_lines"][0] for step in result["steps"]]
        print(n,lines[-1]["legs"][0]["liquid_m3"]-3.e-5,lines[-1]["gas_K"],
              sum(row["gas_work_in_J"] for row in lines),
              sum(row["gas_bath_in_J"] for row in lines))
