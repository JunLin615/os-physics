"""Coherent reflection over a triangular gauge with optional Gaussian illumination."""
import argparse
import cmath
import json
from pathlib import Path

import numpy as np

from os_physics import solve
from .feedback_exchange import replay
from .feedback_phase import audit, reflection


def rule(order, weights):
    """Duffy map with normalized linear amplitude taper on the reference triangle."""
    w = np.asarray(weights, float)
    if (w.shape != (3,) or not np.isfinite(w).all() or w.min() < 0 or w.max() == 0
            or type(order) is not int or order < 2):
        raise ValueError("need three nonnegative weights of positive sum and order >= 2")
    x, g = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((1+x)/2, (1+x)/2, indexing="ij")
    u, v = u.ravel(), v.ravel()
    bary = np.column_stack(((1-u)*(1-v), u, (1-u)*v))
    mass = np.kron(g, g)*(1-u)*(bary @ (w/w.max()))
    return bary, mass/mass.sum()


def fan_rule(order, weights):
    """Integrate from the centroid out to each edge, resolving narrow spots."""
    # Reuse input validation and the degree-two exact taper normalization.
    rule(order, weights)
    w = np.asarray(weights, float)
    w = w/w.max()
    x, g = np.polynomial.legendre.leggauss(order)
    r, t = np.meshgrid((1+x)/2, (1+x)/2, indexing="ij")
    r, t = r.ravel(), t.ravel()
    edge = np.column_stack((1-t, t, np.zeros_like(t)))
    sector = (1-r[:, None])/3 + r[:, None]*edge
    bary = np.vstack([np.roll(sector, k, axis=1) for k in range(3)])
    mass = np.tile(np.kron(g, g)*r, 3)*(bary @ w)
    return bary, mass/mass.sum()


def area_ratio(bary, vertices, face, motion):
    """Physical/reference area from the tangents of the displaced P2 face."""
    d = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    edges = {tuple(sorted(pair)): value for pair, value in
             zip(motion["mid_edges"], motion["mid_displacement_m"])}
    u = np.asarray(motion["displacement_m"])[face]
    tangents = d.T @ vertices + np.einsum("ni,ij,ik->njk", 4*bary-1, d, u)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        grad = 4*(bary[:, i, None]*d[j]+bary[:, j, None]*d[i])
        tangents += grad[:, :, None]*edges[tuple(sorted((face[i], face[j])))]
    normal = np.cross(vertices[1]-vertices[0], vertices[2]-vertices[0])
    displaced = np.cross(tangents[:, 0], tangents[:, 1])
    if not np.all(displaced @ normal > 0):
        raise ValueError("collapsed or reversed face at quadrature point")
    return np.linalg.norm(displaced, axis=1)/np.linalg.norm(normal)


def average(mass, shift, amplitude, floor=1e-12, relative_error=0., common_error=0.,
            *, bary=None, vertex_error=0., integration_error=0., gain_modes=None):
    if not (0 <= vertex_error < np.inf and 0 <= integration_error < np.inf):
        raise ValueError("vertex and integration allowances must be finite and nonnegative")
    if not 0 <= common_error < np.inf:
        raise ValueError("common field error must be finite and nonnegative")
    if not 0 <= relative_error < np.inf:
        raise ValueError("pointwise relative field error must be finite and nonnegative")
    if not 0 <= floor <= 1:
        raise ValueError("relative cancellation floor must lie in [0,1]")
    wave = amplitude*np.exp(1j*shift)
    mean = mass @ wave
    absolute = mass @ abs(wave)
    if not np.isfinite([mean, absolute, mass @ shift]).all():
        raise ValueError("nonfinite reflection")
    row = dict(geometric_rad=float(mass @ shift), mean_r=[float(mean.real), float(mean.imag)],
               mean_reflectance=float(mass @ abs(wave)**2), coherent_reflectance=float(abs(mean)**2))
    row["relative_modulus"] = float(abs(mean)/absolute) if absolute else 0.
    # Independent complex perturbation disks add exactly with nonnegative
    # normalized weights. The angular extrema are the two tangents.
    # One complex gain error multiplies the entire nominal mean.
    row["common_radius"] = float(common_error*abs(mean))
    row["local_radius"] = float(relative_error*absolute)
    # A complex linear gain interpolates three independent vertex errors.
    # Integrate each basis function times the field before taking moduli.
    vertex_norm = 0.
    if bary is not None:
        b = np.asarray(bary, float)
        if (b.shape != (len(mass), 3) or not np.isfinite(b).all() or b.min() < 0
                or np.any(abs(b.sum(axis=1)-1) > 1e-12)):
            raise ValueError("expected one barycentric triple per field sample")
        moments = (mass*wave) @ b
        row["vertex_moments"] = [[float(z.real), float(z.imag)] for z in moments]
        vertex_norm = float(abs(moments).sum())
    elif vertex_error or gain_modes is not None:
        raise ValueError("vertex gain requires barycentric coordinates")
    row["vertex_radius"] = vertex_error*vertex_norm
    mode_budget = 0.
    if gain_modes is not None:
        modes = np.asarray(gain_modes, float)
        if (modes.ndim != 2 or modes.shape[1] != 3 or not len(modes)
                or not np.isfinite(modes).all()):
            raise ValueError("each gain mode needs three finite real vertex coefficients")
        # Each signed pattern has one independent complex unit-disk coefficient.
        projections = modes @ moments
        row["gain_mode_radii"] = abs(projections).tolist()
        mode_budget = float(abs(modes).sum())
    # Assume absolute integration error <= epsilon separately on the
    # normalized mean, mean modulus and each of the three complex moments.
    row["integration_radius"] = integration_error*(1+common_error+relative_error+3*vertex_error+mode_budget)
    row["mean_modulus"] = float(absolute)
    radius = (row["local_radius"] + row["common_radius"] + row["vertex_radius"]
              + row["integration_radius"] + sum(row.get("gain_mode_radii", [])))
    if not np.isfinite(radius):
        raise ValueError("field uncertainty outside numerical range")
    row["field_radius"] = radius
    if abs(mean) <= floor*absolute:
        row["unresolved"] = "near cancellation of reflected fields"
    elif abs(mean) <= radius:
        row["unresolved"] = "field uncertainty includes zero"
    else:
        row["phase_half_width_rad"] = float(np.arcsin(radius/abs(mean)))
        row["bench_phase_rad"] = cmath.phase(mean)
    return row


def study(archive, weights, orders, optical=None, *, waist_m=None, deformed=False, floor=1e-12,
          relative_error=0., common_error=0., fan=False, vertex_error=0., integration_error=0.,
          ray_radius=None, center_bary=None, gain_modes=None, precision_check=False,
          calibration=None):
    if not 0 <= integration_error < np.inf:
        raise ValueError("expected nonnegative finite integration allowance")
    if waist_m is not None and not 0 < waist_m < np.inf:
        raise ValueError("expected finite positive Gaussian field radius")
    result = replay(archive, include_fields=True)
    fields = result["assembly"]
    call = archive["calls"][-1]
    check = audit(call)
    query = call["query"]
    layer, = query["stack"]["layers"]
    wavelength = query["wavelength_nm"]
    case = archive["request"][0]
    body = case["structure"]
    face, = case["triangles"]
    vertices = np.asarray(body["nodes_m"])[face]
    center = vertices.mean(axis=0)
    if center_bary is not None:
        b = np.asarray(center_bary, float)
        if (waist_m is None or b.shape != (3,) or not np.isfinite(b).all()
                or abs(b.sum()-1) > 1e-12):
            raise ValueError("need a waist and three finite center coordinates summing to one")
        center = b @ vertices
    motion = {k: fields["structure"][k] for k in ("displacement_m", "mid_edges", "mid_displacement_m")}
    rows = []
    for order in orders:
        bary, mass = (fan_rule if fan else rule)(order, weights)
        xyz = bary @ vertices
        points = xyz.tolist()
        if waist_m is not None:
            radius = np.linalg.norm(xyz-center, axis=1)
            mass *= np.exp(-(radius/waist_m)**2)
        if deformed:
            mass *= area_ratio(bary, vertices, face, motion)
        norm = mass.sum()
        if not 0 < norm < np.inf:
            raise ValueError("unresolved illumination integral")
        mass /= norm
        surface = solve(dict(kind="transfer", operation="surface", source="synthetic weighted gauge",
                             frame=body["frame"], mesh_frame=body["frame"], nodes_m=body["nodes_m"],
                             triangles=[face], temperature_K=fields["temperature_K"],
                             points_m=points, **motion))
        if surface["covered_indices"] != list(range(len(points))):
            raise ValueError("expected ordered complete coverage")
        shift = 4*np.pi*np.asarray(surface["displacement_m"])[:, 2]/(wavelength*1e-9)
        dt = np.asarray(surface["temperature_K"])-query["reference_K"]
        amplitude = np.array([reflection(layer["n"]+t*layer["dn_dK"],
                                         layer["thickness_nm"]*(1+t*layer["expansion_per_K"]),
                                         wavelength) for t in dt])
        budget = integration_error
        estimate = {}
        if ray_radius is not None:
            from .feedback_bound import allowance
            try:
                bound = allowance(order, ray_radius, norm, waist_m, vertices, face, motion,
                                  deformed, np.asarray(fields["temperature_K"])[face]
                                  -query["reference_K"], layer, wavelength)
                estimate["gauss_bound"] = bound
                budget += bound
            except ValueError as exc:
                estimate["bound_unresolved"] = str(exc)
        row = dict(**estimate, order=order, relative_weight=float(norm),
                   **average(mass, shift, amplitude, floor, relative_error, common_error,
                             bary=bary, vertex_error=vertex_error, integration_error=budget,
                             gain_modes=gain_modes))
        if calibration is not None:
            from .feedback_temperature import sweep, spatial_range
            row["calibration_only"] = sweep(mass, bary, shift, dt, layer, wavelength,
                                            **calibration)
            if ray_radius is not None:
                try:
                    uniform = allowance(order, ray_radius, norm, waist_m, vertices, face, motion,
                                        deformed, np.asarray(fields["temperature_K"])[face]
                                        -query["reference_K"], layer, wavelength,
                                        temperature_K=calibration["temperature_K"],
                                        axial_m=calibration.get("axial_m"))
                    row["calibration_spatial"] = spatial_range(row["calibration_only"], uniform)
                except ValueError as exc:
                    row["calibration_spatial"] = dict(unresolved=str(exc))
        if precision_check:
            from .feedback_precision import check as precision_audit
            row.update(precision_audit(mass, surface["temperature_K"], surface["displacement_m"],
                             layer, query["reference_K"], wavelength, row["mean_r"]))
            if calibration is not None:
                from .feedback_precision import endpoints
                row["calibration_check"] = endpoints(mass, bary, face, fields, layer,
                    query["reference_K"], wavelength, row["calibration_only"])
        if "bound_unresolved" in row:
            row.pop("bench_phase_rad", None)
            row.pop("phase_half_width_rad", None)
            row["unresolved"] = row["bound_unresolved"]
        if rows:
            row["change_r"] = float(np.linalg.norm(np.subtract(row["mean_r"], rows[-1]["mean_r"])))
            row["max_integral_change"] = max(
                row["change_r"], abs(row["mean_modulus"]-rows[-1]["mean_modulus"]),
                float(np.linalg.norm(np.subtract(row["vertex_moments"],
                                                 rows[-1]["vertex_moments"]), axis=1).max()))
            row["change_weight"] = abs(float(norm)-rows[-1]["relative_weight"])
            row["change_radius"] = abs(row["field_radius"]-rows[-1]["field_radius"])
        if optical is not None:
            response = optical(dict(query, points_m=points, surface=surface))
            waves = np.array([complex(*s["reference_r"]) for s in response["result"]["samples"]])
            if waves.shape != shift.shape or not np.isfinite(waves).all():
                raise ValueError("invalid optical field")
            row["max_complex_error"] = float(max(abs(waves-amplitude*np.exp(1j*shift))))
        rows.append(row)
    return dict(provenance=result["provenance"], archive_probe_error=check["max_complex_error"],
                weights=weights, waist_m=waist_m, deformed=deformed, floor=floor,
                relative_error=relative_error, common_error=common_error, vertex_error=vertex_error,
                integration_error=integration_error, fan=fan, ray_radius=ray_radius, rows=rows,
                center_bary=center_bary, gain_modes=gain_modes, precision_check=precision_check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--weights", type=float, nargs=3, default=[1, 4, 1])
    parser.add_argument("--orders", type=int, nargs="+", default=[4, 8, 16])
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--waist-m", type=float)
    parser.add_argument("--deformed", action="store_true")
    parser.add_argument("--floor", type=float, default=1e-12)
    parser.add_argument("--relative-error", type=float, default=0.)
    parser.add_argument("--common-error", type=float, default=0.)
    parser.add_argument("--vertex-error", type=float, default=0.)
    parser.add_argument("--integration-error", type=float, default=0.)
    parser.add_argument("--ray-radius", type=float)
    parser.add_argument("--fan", action="store_true")
    parser.add_argument("--center-bary", type=float, nargs=3)
    parser.add_argument("--gain-mode", type=float, nargs=3, action="append")
    parser.add_argument("--precision-check", action="store_true")
    parser.add_argument("--calibration", type=Path, help="shared temperature and gain JSON")
    args = parser.parse_args()
    optical = None
    if args.live:
        from os_photonics import solve as optical
    data = study(json.loads(args.file.read_text()), args.weights, args.orders, optical,
                 waist_m=args.waist_m, deformed=args.deformed, floor=args.floor,
                 relative_error=args.relative_error, common_error=args.common_error, fan=args.fan,
                 vertex_error=args.vertex_error, integration_error=args.integration_error,
                 ray_radius=args.ray_radius, center_bary=args.center_bary,
                 gain_modes=args.gain_mode, precision_check=args.precision_check,
                 calibration=json.loads(args.calibration.read_text()) if args.calibration else None)
    if args.live:
        from .feedback_exchange import revision
        import os_photonics
        data["live_photonics"] = revision(os_photonics)
    print(json.dumps(data, allow_nan=False))
