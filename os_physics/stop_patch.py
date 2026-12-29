"""Steady pressure-dependent thermal patch on a compliant unilateral stop."""
from copy import deepcopy
import math

import numpy as np

from . import solve as forward
from ._stops import _samples


def solve(model, anchor, source, bath_K, background_W_m2K, slope_W_m2K_Pa,
          initial_Pa=0., relaxation=.5, tolerance_Pa=.01, max_iterations=80):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe the pressure law source")
    if (model.get("kind")!="parts" or not model.get("thermal")
            or model["thermal"].get("times_s") is not None):
        raise ValueError("stop_patch requires a steady thermal parts model")
    if "gap_m" not in model["anchors"].get(anchor,{}).get("stop",{}):
        raise ValueError("choose an anchor with a unilateral stop")
    if (any(type(v) not in (float,int) or not math.isfinite(v)
            for v in (bath_K,background_W_m2K,slope_W_m2K_Pa,initial_Pa,relaxation,tolerance_Pa))
            or min(initial_Pa,background_W_m2K,slope_W_m2K_Pa)<0
            or min(tolerance_Pa,bath_K,relaxation)<=0 or relaxation>1
            or type(max_iterations) is not int or max_iterations<1):
        raise ValueError("check stop_patch coefficients, temperature and iteration settings")
    case = deepcopy(model)
    thermal = case["thermal"]
    baths = thermal.get("thermal_baths") or {}
    if anchor in baths:
        raise ValueError("omit ordinary bath at feedback anchor")
    pressure = initial_Pa
    trace = []
    for iteration in range(max_iterations):
        thermal["thermal_baths"] = dict(baths)
        h = background_W_m2K+slope_W_m2K_Pa*pressure
        if np.any(h):
            law = h if iteration==0 else dict(samples=h.reshape(count,-1).tolist(),subdivisions=depth)
            thermal["thermal_baths"][anchor] = dict(h_W_m2K=law,bath_K=bath_K)
        result = forward(case)
        fields = result["fields"]
        state = fields["structure"]
        if iteration==0:
            mesh = result["case"]["structure"]
            stop = mesh["stops"][result["anchors"][anchor]["stop_index"]]
            count = len(stop["faces"])
            depth = stop.get("subdivisions",0)
            B,weights,points,_ = _samples([stop],np.asarray(mesh["nodes_m"]),mesh["tetrahedra"],
                                          state.get("mid_edges"),state["dofs"])
        u = np.asarray(state["displacement_m"]+state.get("mid_displacement_m",[])).ravel()
        actual = stop["stiffness_N_m3"]*np.maximum(0.,B@u-stop["gap_m"])
        mismatch = actual-pressure
        error = float(np.max(abs(mismatch)))
        heat = fields["thermal_baths"][-1]["heat_W"] if np.any(h) else 0.
        trace.append(dict(max_mismatch_Pa=error,compression_N=float(weights@actual),heat_W=heat))
        if error<=tolerance_Pa:
            return dict(source=source,anchor=anchor,trace=trace,result=result,
                        heat_W=heat,compression_N=float(weights@actual),
                        conductance_W_K=float(weights@np.broadcast_to(h,weights.shape)),
                        points_m=points.tolist(),area_weights_m2=weights.tolist(),
                        pressure_Pa=actual.tolist(),max_mismatch_Pa=error)
        pressure = (1-relaxation)*pressure+relaxation*actual
    raise RuntimeError(f"local stop pressure mismatch {error:g} Pa; check relaxation, mesh and initial_Pa")
