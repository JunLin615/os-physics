"""Synthetic biased end mirror, with a separate stress-free analytic control."""
import json
from pathlib import Path
import sys

from os_physics import solve


def offset(n, bias_m=.001, mismatch=0., mirror_axes="yz", steps=4):
    from benchmarks.enthalpy import combined
    model = combined()
    model.update(source="synthetic biased bonded mirror", mirrors=dict(heater=500e-9),
                 order=2, mirror_axes=mirror_axes)
    for part in model["parts"].values():
        part["shape"] = [n]*3
    anchors = model["anchors"]
    del anchors["support"]["fixed_axes"]
    for side, sign in (("-", -1), ("+", 1)):
        anchors["pad"+side] = dict(part="base", face="y"+side,
                                    foundation=dict(stiffness_N_m3=1e11*(1+sign*mismatch)))
    t = model["thermal"]
    t.update(times_s=[10*i/steps for i in range(2*steps+1)],
             pose_indices=[2*steps], power_scale=[1]*steps+[0]*steps)
    t["absorption"].update(points_m=[[.02, .005+bias_m, .005]],
                           cell_edges_m=[[0, 0, .01], [0, .006, 0]])
    sensor = t["thermometers"]["offset"]
    for name, dy in (("left", -.0001), ("right", .0001)):
        shifted = [[x, y+dy, z] for x, y, z in sensor["nodes_m"]]
        t["thermometers"][name] = dict(sensor, nodes_m=shifted)
    return model


def dilatation(variable=True):
    model = offset(2, mismatch=.1)
    model["source"] = "synthetic mirror with nonzero Poisson ratios"
    for key, nu, slope in [("A", .22, 3e-7), ("B", .31, -6e-7)]:
        m = model["materials"][key]
        m["nu"] = nu
        if variable:
            m["alpha_law"] = dict(slope_per_K2=slope, range_delta_K=[-20, 40])
    return model


def oriented(sign):
    """Rotate only the tip principal axes, keeping mean expansion unchanged."""
    model = dilatation()
    tip = model["materials"]["B"]
    alpha = tip.pop("alpha_per_K")
    tip["principal_expansion"] = dict(
        axes=[[.8, sign*.6, 0], [-sign*.6, .8, 0], [0, 0, 1]],
        alpha_per_K=[1.25*alpha, .75*alpha, alpha])
    tip["alpha_law"]["slope_per_K2"] = [tip["alpha_law"]["slope_per_K2"]]*3
    return model


def free(n, order):
    """T-300 = 1000 x K, homogeneous expansion, six rigid modes removed."""
    model = json.loads((Path(__file__).parents[1]/"examples/thermal_parts.json").read_text())
    model.update(order=order, mirrors=dict(heater=500e-9))
    for part in model["parts"].values():
        part.update(shape=[n]*3, material="A")
    del model["materials"]["B"], model["thermal"]["conductivity_W_mK"]["B"]
    anchors = model["anchors"]
    del anchors["support"]["fixed_axes"]
    anchors.update(origin=dict(part="base", point_m=[0, 0, 0], fixed_axes=[0, 1, 2]),
                   axial=dict(part="tip", point_m=[.02, 0, 0], fixed_axes=[1, 2]),
                   lateral=dict(part="base", point_m=[0, .01, 0], fixed_axes=[2]))
    return model


def report(model, steps):
    out = solve(model)
    m, fields = out["anchors"]["heater"]["mirror"], out["fields"]
    sensors = fields["thermometers"]
    temperatures = [sensors[k]["history_K"][steps] for k in ("left", "offset", "right")]
    return dict(gradient_ppm=[v*1e6 for v in m["path_gradient"][1:]],
                rms_nm=m["residual_rms_m"]*1e9, switch_K=temperatures,
                mapped_W=fields["projection"]["mapped_W"],
                max_imbalance_J=max(abs(r["imbalance_J"]) for r in fields["intervals"]))


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    if "--oriented" in sys.argv:
        model = oriented(-1 if "--reverse" in sys.argv else 1)
        print(json.dumps(model if "--emit" in sys.argv else report(model, 4)))
    elif "--dilatation" in sys.argv:
        model = dilatation("--constant" not in sys.argv)
        print(json.dumps(model if "--emit" in sys.argv else report(model, 4)))
    elif "--emit" in sys.argv:
        print(json.dumps(offset(2, mismatch=.1)))
    else:
        for n in (2, 4):
            for axes, dy, skew, steps in (("", 0, 0, 4), ("yz", 0, 0, 4),
                                          ("yz", .001, 0, 4), ("yz", .001, .1, 4),
                                          ("yz", .001, .1, 8)):
                print(json.dumps(dict(n=n, axes=axes, dy=dy, skew=skew, steps=steps,
                                      **report(offset(n, dy, skew, axes, steps), steps))))
