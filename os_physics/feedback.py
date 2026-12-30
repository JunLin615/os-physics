"""Optional steady optical feedback on a fixed set of surface patches."""
import json
from math import fsum
import numpy as np
from . import solve, transfer
from .photonics import with_beam


def iterate(case, beam, optical_solve, *, dn_per_K, dk_per_K, range_K, source,
            tolerance_K=1e-7, relaxation=.8, max_iterations=40,
            target_normals=None, incident_directions=None, max_angle_deg=None,
            thickness_expansion_per_K=None, initial_temperature_K=None,
            optical_budget_W=None):
    """Optical callback accepts a list of beam cases and returns ordered calculations."""
    if (case["kind"]!="assembly" or case.get("times_s") is not None or beam["task"]!="beam"
            or not source or not 0 < relaxation <= 1 or not 0 < tolerance_K < np.inf
            or not 0 < range_K[0] < range_K[1]):
        raise ValueError("check steady assembly, beam, law provenance, temperature bounds and iteration controls")
    if optical_budget_W is not None and not 0 <= optical_budget_W < np.inf:
        raise ValueError("use a finite nonnegative optical watt budget")
    layers = beam["stack"]["layers"]
    if len(layers)!=len(dn_per_K) or len(layers)!=len(dk_per_K):
        raise ValueError("provide one n and k slope per film layer")
    if thickness_expansion_per_K is not None:
        alpha = np.asarray(thickness_expansion_per_K, float)
        if alpha.shape != (len(layers),) or not np.isfinite(alpha).all():
            raise ValueError("provide one finite thickness expansion coefficient per film")
        for layer in layers:
            if not 0 < layer.get("thickness_nm", 0) < np.inf:
                raise ValueError("expansion requires positive reference thickness_nm")
    rays = beam["rays"]
    orientation = {}
    if any(v is not None for v in (target_normals, incident_directions, max_angle_deg)):
        if any(v is None for v in (target_normals, incident_directions, max_angle_deg)):
            raise ValueError("provide target_normals, incident_directions and max_angle_deg together")
        normals = transfer._normals(target_normals, len(rays))
        directions = transfer._normals(incident_directions, len(rays))
        cosines = -np.einsum("ij,ij->i", normals, directions)
        if np.any(cosines <= 0) or any("angle_deg" in ray for ray in rays):
            raise ValueError("use front-facing rays and omit angle_deg for oriented feedback")
        angles = np.degrees(np.arccos(np.clip(cosines, 0, 1)))
        rays = [dict(ray, angle_deg=float(angle)) for ray, angle in zip(rays, angles)]
        orientation = dict(target_normals=target_normals, max_angle_deg=max_angle_deg)
    points = [ray["point_m"] for ray in rays]
    frame = case["structure"]["frame"]
    temperature = np.full(len(points), float(case["reference_K"]))
    if initial_temperature_K is not None:
        initial = np.asarray(initial_temperature_K, float)
        if (initial.shape not in ((), temperature.shape) or not np.isfinite(initial).all()
                or np.any(initial < range_K[0]) or np.any(initial > range_K[1])):
            raise ValueError("provide a finite initial temperature in range, scalar or per ray")
        temperature[:] = initial
    trace = []
    for _ in range(max_iterations):
        requests = []
        for T,ray in zip(temperature,rays):
            if not range_K[0] <= T <= range_K[1]:
                raise ValueError("outside optical material temperature range")
            delta = T-case["reference_K"]
            films = []
            for i, (layer,dn,dk) in enumerate(zip(layers,dn_per_K,dk_per_K)):
                n,k = layer["n"]
                index = [n+delta*dn,k+delta*dk]
                if not 0 < index[0] < np.inf or not 0 <= index[1] < np.inf:
                    raise ValueError("expected positive real index and passive extinction")
                film = dict(layer, n=index)
                if thickness_expansion_per_K is not None:
                    thickness = layer["thickness_nm"]*(1+delta*alpha[i])
                    if not 0 < thickness < np.inf:
                        raise ValueError("nonpositive or nonfinite expanded film thickness")
                    film["thickness_nm"] = float(thickness)
                films.append(film)
            requests.append(dict(beam,rays=[ray],stack=dict(beam["stack"],layers=films)))
        calculations = optical_solve(requests)
        if len(calculations)!=len(rays):
            raise ValueError("missing beam calculation")
        watts, defects = [], []
        for request,calc in zip(requests,calculations):
            heat = with_beam(case,calc)["absorption"]
            if calc["input"]!=request or heat["points_m"]!=[request["rays"][0]["point_m"]]:
                raise ValueError("optical response does not match requested ray")
            # One request per ray. Sum absolute defects before combining rays
            # so opposite signed errors cannot cancel in the thermal ledger.
            band, = calc["result"]["bands"].values()
            incident = request["rays"][0]["power_W"]
            if abs(band["incident_W"]-incident) > 1e-10:
                raise ValueError("optical incident watts do not match ray power")
            deposited = heat["total_W"]
            defects.append(abs(fsum((incident, -band["reflected_W"],
                                     -band["transmitted_W"], -deposited))))
            watts.append(deposited)
        optical_defect = fsum(defects)
        if optical_budget_W is not None and optical_defect > optical_budget_W:
            raise ValueError("sum of absolute ray power defects exceeds optical budget")
        load = dict(frame=frame,source=source,points_m=points,power_W=watts,total_W=sum(watts),**orientation)
        result = solve(dict(case,absorption=load))
        structure = result["structure"]
        motion = {k:structure[k] for k in ("displacement_m","mid_edges","mid_displacement_m")
                  if k in structure}
        surface = solve(dict(kind="transfer", operation="surface", frame=frame, source=source,
                             mesh_frame=frame, points_m=points, nodes_m=case["structure"]["nodes_m"],
                             triangles=case["triangles"], temperature_K=result["temperature_K"],
                             tolerance_m=case.get("tolerance_m",1e-9), **orientation, **motion))
        if orientation:
            surface["incident_directions"] = directions.tolist()
            surface["local_angle_deg"] = angles.tolist()
        if surface["uncovered_indices"]:
            raise ValueError("uncovered optical sampling point")
        actual = np.array(surface["temperature_K"])
        if np.any((actual < range_K[0]) | (actual > range_K[1])):
            raise ValueError("outside optical material temperature range")
        mismatch = actual-temperature
        error = float(np.max(abs(mismatch)))
        trace.append(dict(mismatch_K=error, absorbed_W=sum(watts), balance_W=result["balance_W"],
                          optical_defect_W=optical_defect))
        if error <= tolerance_K:
            return dict(trace=trace, surface=surface, assembly=result, absorption=load,
                        optical_temperature_K=temperature.tolist(), calculations=calculations)
        temperature += relaxation*mismatch
    raise RuntimeError("optical feedback unresolved, check temperature bounds and relaxation")


def main():
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("assembly","beam","law"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    try:
        from os_photonics import solve as optical
        case,beam,law = [json.loads(p.read_text(encoding="utf8"))
                         for p in (args.assembly,args.beam,args.law)]
        print(json.dumps(iterate(case,beam,optical,**law),allow_nan=False))
    except (ImportError, OSError, RuntimeError, TypeError, KeyError, IndexError, ValueError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
