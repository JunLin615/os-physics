"""Import a beam calculation from OS Photonics without runtime dependencies."""
import numpy as np


def with_beam(case, calculation, *, tolerance_W=1e-10, tolerance_m=1e-9):
    """Replace the absorption input after verifying the optical energy ledger."""
    if case["kind"] != "assembly" or calculation["input"]["task"] != "beam":
        raise ValueError("expected an assembly and a Photonics beam calculation")
    if min(tolerance_W, tolerance_m) < 0 or not np.isfinite([tolerance_W, tolerance_m]).all():
        raise ValueError("use finite nonnegative optical tolerances")
    result = calculation["result"]
    heat = result["heat"]
    if not heat or not result["bands"]:
        raise ValueError("need integrated film absorption, check optical coverage")
    total = 0.
    for name, band in result["bands"].items():
        p,r,t,a = [band[key+"_W"] for key in ("incident","reflected","transmitted","absorbed")]
        if (band["uncovered_W"] != 0 or not np.isfinite([p,r,t,a]).all() or min(p,r,t,a)<0
                or abs(p-r-t-a) > tolerance_W):
            raise ValueError(f"incomplete or unbalanced optical band {name}")
        total += a
    if not np.isfinite([total, heat["total_W"], result["balance_error_W"]]).all() or (
            max(abs(total-heat["total_W"]), abs(result["balance_error_W"])) > tolerance_W):
        raise ValueError("check optical watt balance")
    points = np.asarray(heat["points_m"], float)
    watts = np.asarray(heat["power_W"], float)
    if (points.shape != (len(watts),3) or not np.isfinite(points).all()
            or np.any(watts < 0) or not np.isfinite(watts).all()
            or abs(watts.sum()-total)>tolerance_W):
        raise ValueError("check point powers")
    if watts.sum() > 0:
        centroid = np.asarray(result["centroid_m"], float)
        if (centroid.shape != (3,) or not np.isfinite(centroid).all()
                or np.linalg.norm(np.average(points,axis=0,weights=watts)-centroid)>tolerance_m):
            raise ValueError("check optical centroid")
    if heat["frame"] != case["structure"]["frame"]:
        raise ValueError("transform optical and thermal coordinates into one frame first")
    metadata = dict(case.get("metadata", {}), beam_input=calculation["input"],
                    optical_balance_W=result["balance_error_W"], optical_centroid_m=result["centroid_m"])
    return dict(case, absorption=heat, metadata=metadata)
