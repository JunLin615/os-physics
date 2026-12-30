"""Small-signal reference at 293.15 K, independent of the held-out readings."""
import argparse
from cmath import cosh, phase, sqrt
import json
from math import log10, pi
from pathlib import Path

from os_physics import solve


SOURCE = "https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm"
K = (-1.4087,1.3982,.2543,-.6260,.2334,.4256,-.4658,.1650,-.0199)
CP = (22.0061,-127.5528,303.647,-381.0098,274.0328,-112.9212,24.7593,-2.239153,0.)


def reference(temperature):
    if not 4 <= temperature <= 300:
        raise ValueError("outside common NIST 304 data range")
    x = log10(temperature)
    def fit(coefficients):
        v = 0.
        for a in reversed(coefficients):
            v = v*x+a
        return 10**v
    return fit(K),fit(CP)


def case(k,cp):
    # Study assumptions only. No power or timing calibration of a physical rod.
    d = .003175
    area = pi*d*d/4
    return dict(kind="fin_impedance",length_m=.15,axial_W_m_K=k*area,
                capacity_J_m_K=8030*cp*area,side_W_m_K=40*pi*d,
                probes=[dict(span_m=[.006,.008],capacity_J_K=.004,contact_W_K=.01,
                             lead_W_K=.001,lead_capacity_J_K=.03),
                        dict(span_m=[.013,.015],capacity_J_K=.002,contact_W_K=.01,
                             lead_W_K=0.)],frequency_Hz=[.01,.02])


def response(model):
    data = solve(model)
    rows = []
    for i,f in enumerate(model["frequency_Hz"]):
        w = 2*pi*f
        q = sqrt((model["side_W_m_K"]+1j*w*model["capacity_J_m_K"])/model["axial_W_m_K"])
        length = model["length_m"]
        point = cosh(q*(length-.014))/cosh(q*(length-.007))
        def port(j):
            return complex(data["real_K_W"][i][j][0],data["imag_K_W"][i][j][0])
        loaded = port(3)/port(2)
        rows.append(dict(frequency_Hz=f,point_gain=abs(point),point_delay_s=-phase(point)/w,
                         loaded_gain=abs(loaded),loaded_delay_s=-phase(loaded)/w,
                         apparent_delay_bias_s=-phase(loaded/point)/w,
                         far_amplitude_K_per_mW=abs(port(3))*.001))
    a,b = rows
    if b["frequency_Hz"]!=2*a["frequency_Hz"]:
        raise ValueError("need fundamental and second harmonic")
    # Argument of the complex second harmonic divided by squared fundamental.
    lag = a["loaded_delay_s"]-b["loaded_delay_s"]
    from math import remainder
    return dict(tones=rows,clock_cancelled_rad=remainder(2*pi*b["frequency_Hz"]*lag,2*pi))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save",type=Path,help="write a new reference fin_impedance input")
    args = parser.parse_args()
    k,cp = reference(293.15)
    model = case(k,cp)
    model["metadata"] = dict(source=SOURCE,reference_K=293.15,
                             scope="synthetic geometry and sensors with frozen reference fits")
    if args.save:
        with args.save.open("x") as out:
            json.dump(model,out,indent=2)
            out.write("\n")
    print(json.dumps(dict(k_W_m_K=k,cp_J_kg_K=cp,diffusivity_m2_s=k/(8030*cp),
                          reference=response(model),effective_comparison=response(case(3.74382,502))),
                     indent=2,allow_nan=False))


if __name__=="__main__":
    main()
