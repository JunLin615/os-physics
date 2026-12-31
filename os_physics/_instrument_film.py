"""Temperature-dependent absorption on a deformed instrument mirror."""
import numpy as np

from .photonics import _checked_beam


def _film_request(law, temperature, angle, frame, point, watts):
    delta = temperature-law["reference_K"]
    films = []
    for layer in law["layers"]:
        n = layer["n"]+delta*layer["dn_per_K"]
        k = layer["k"]+delta*layer["dk_per_K"]
        thickness = layer["thickness_nm"]*(1+delta*layer.get("alpha_per_K", 0.))
        if not (0 < n < np.inf and 0 <= k < np.inf and 0 < thickness < np.inf):
            raise ValueError("require passive index and positive expanded film thickness")
        films.append(dict(n=[n, k], thickness_nm=thickness))
    if not films:
        raise ValueError("provide at least one coating layer")
    stack = dict(substrate_n=law["substrate_n"], layers=films)
    if "incident_n" in law:
        stack["incident_n"] = law["incident_n"]
    ray = dict(point_m=point, power_W=watts, band="incident", angle_deg=angle,
               wavelength_nm=law["wavelength_nm"], polarization=law["polarization"])
    return dict(task="beam", frame=frame, source=law["source"], stack=stack, rays=[ray])


def _calculate(request):
    try:
        from os_photonics import solve
    except ImportError as exc:
        raise ValueError("install OS Photonics and Node for live coating calculations") from exc
    return solve(request)


def coat(face, index, hit, direction, watts, law):
    row = face["history"][index]
    triangle = face["triangles"][hit["triangle"]]
    a, b, c = np.add(face["points_m"], row["displacement_m"])[triangle]
    normal = np.cross(b-a, c-a)
    normal = normal / np.linalg.norm(normal)
    if hit.get("coating_side") == "back":
        normal = -normal
    cosine = float(-normal @ direction)
    if cosine <= 0:
        raise ValueError("coating requires a front-facing hit")
    angle = float(np.degrees(np.arccos(min(1., cosine))))
    u, v = np.linalg.lstsq(np.column_stack([b-a, c-a]), hit["point_m"]-a, rcond=None)[0]
    temp = float([1-u-v, u, v] @ np.asarray(row["temperature_K"])[triangle])
    knots = np.asarray(law["temperature_K"], float)
    if (knots.ndim != 1 or len(knots) < 2 or not np.isfinite(knots).all()
            or knots[0] <= 0 or np.any(np.diff(knots) <= 0) or not knots[0] <= temp <= knots[-1]
            or not isinstance(law["source"], str) or not law["source"].strip()):
        raise ValueError("give coating provenance and increasing temperature range covering hit")
    hit.update(temperature_K=temp, angle_deg=angle)
    if "port_angle_deg" in law:
        if abs(angle-law["port_angle_deg"]) > law["angle_tolerance_deg"]:
            raise ValueError("incidence outside filmports angle tolerance")
        hit.update(wavelength_nm=law["wavelength_nm"], reference_planes_nm=law["reference_planes_nm"])
    if law["model"] == "table":
        fractions = np.asarray(law["absorptance"], float)
        if fractions.shape != knots.shape or not ((0 <= fractions) & (fractions <= 1)).all():
            raise ValueError("give absorptance in [0,1] at each temperature")
        alpha = float(np.interp(temp, knots, fractions))
        transmission = np.asarray(law.get("transmittance", np.zeros_like(knots)), float)
        if transmission.shape != knots.shape or not ((0 <= transmission) & (transmission+fractions <= 1)).all():
            raise ValueError("give passive transmittance at each temperature")
        tau = float(np.interp(temp, knots, transmission))
        hit.update(absorbed_W=watts*alpha, reflected_W=watts*max(0., 1-alpha-tau), transmitted_W=watts*tau)
    elif law["model"] == "photonics":
        request = _film_request(law, temp, angle, face["frame"], hit["point_m"], watts)
        calculation = _calculate(request)
        heat, _ = _checked_beam(calculation, 1e-10, 1e-9)
        if calculation["input"] != request or heat["frame"] != face["frame"]:
            raise ValueError("unexpected coating calculation or coordinate frame")
        band = calculation["result"]["bands"]["incident"]
        hit.update(absorbed_W=heat["total_W"], reflected_W=band["reflected_W"],
                   transmitted_W=band["transmitted_W"], calculation=calculation)
    else:
        raise ValueError("choose table or photonics coating model")

    if law.get("reenter") and hit["transmitted_W"] > 0:
        n = law.get("incident_n", 1.)
        substrate = law.get("substrate_n", n)
        if any(type(x) not in (int, float) or not 0 < x < np.inf for x in (n, substrate)):
            raise ValueError("reentry requires real positive indices")
        tangent = (direction+cosine*normal)*(n/substrate)
        remainder = 1-float(tangent @ tangent)
        if remainder <= 0:
            raise ValueError("no forward propagating transmission for these indices")
        hit.update(transmitted_direction=(tangent-np.sqrt(remainder)*normal).tolist(),
                   transmitted_n=substrate)
