"""Import a beam calculation from OS Photonics without runtime dependencies."""
import numpy as np


def _audit_rays(rays, bands, points, watts, tolerance_W, tolerance_m):
    """Cross-check input rays against ordered heat samples and band sums."""
    if rays is None:
        return dict(scope="aggregate")
    if not rays or len(rays) != len(watts):
        raise ValueError("provide one heat sample per incident ray")
    x = np.asarray([r["point_m"] for r in rays], float)
    p = np.asarray([r["power_W"] for r in rays], float)
    if (x.shape != points.shape or p.shape != watts.shape or not np.isfinite(x).all()
            or not np.isfinite(p).all() or np.any(p <= 0)):
        raise ValueError("check incident ray coordinates and positive powers")
    error = float(np.max(np.linalg.norm(x - points, axis=1)))
    if error > tolerance_m or np.any(watts - p > tolerance_W):
        raise ValueError("heat locations or powers inconsistent with incident rays")
    sums = {}
    for ray, incident, absorbed in zip(rays, p, watts):
        # A single-band callback may omit the label on its input ray.
        label = ray.get("band", next(iter(bands)) if len(bands) == 1 else None)
        if label not in bands:
            raise ValueError("incident ray references unknown band")
        pair = sums.setdefault(label, np.zeros(2))
        pair += incident, absorbed
    if sums.keys() != bands.keys():
        raise ValueError("band without incident rays")
    for label, pair in sums.items():
        reported = [bands[label]["incident_W"], bands[label]["absorbed_W"]]
        if np.max(np.abs(pair - reported)) > tolerance_W:
            raise ValueError(f"check incident and absorbed watts for band {label}")
    return dict(scope="rays", count=len(rays), max_position_error_m=error)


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
    if (watts.ndim != 1 or not watts.size or points.shape != (len(watts),3) or not np.isfinite(points).all()
            or np.any(watts < 0) or not np.isfinite(watts).all()
            or abs(watts.sum()-total)>tolerance_W):
        raise ValueError("check point powers")
    audit = _audit_rays(calculation["input"].get("rays"), result["bands"], points, watts,
                        tolerance_W, tolerance_m)
    if watts.sum() > 0:
        centroid = np.asarray(result["centroid_m"], float)
        if (centroid.shape != (3,) or not np.isfinite(centroid).all()
                or np.linalg.norm(np.average(points,axis=0,weights=watts)-centroid)>tolerance_m):
            raise ValueError("check optical centroid")
    if heat["frame"] != case["structure"]["frame"]:
        raise ValueError("transform optical and thermal coordinates into one frame first")
    metadata = dict(case.get("metadata", {}), beam_input=calculation["input"], optical_audit=audit,
                    optical_balance_W=result["balance_error_W"], optical_centroid_m=result["centroid_m"])
    return dict(case, absorption=heat, metadata=metadata)
