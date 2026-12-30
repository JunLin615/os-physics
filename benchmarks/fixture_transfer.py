"""Freeze the two coupled fixture solutions and exchange integrated heat loads."""
import argparse
import json

import numpy as np
from scipy.sparse import csr_matrix

from os_physics import solid, stop_patch
from os_physics._stops import _rule
from os_physics.mesh import solve as mesh
from .finite_fixture import case
from .fixture_curves import _shape
from .fixture_flux import _brick, _tetra, L, W, D
from .fixture_frozen import at_vertices
from .fixture_gradient import brick
from .fixture_hex import Fixture, _line, _tensor, _responses
from .fixture_patch import case as patch

SIZE = np.array([L, W, D])
BATH = 299.02
GAP = 17.21
SLOPE = -.002


def basis(points, counts, method):
    """Rows on the registered fixture grid, including boundaries."""
    counts = np.asarray(counts)
    scaled = np.asarray(points)/SIZE*counts
    if (scaled.ndim != 2 or scaled.shape[1] != 3 or not np.isfinite(scaled).all()
            or np.any(scaled < -1e-10) or np.any(scaled > counts+1e-10)):
        raise ValueError("outside registered fixture")
    scaled = scaled.clip(0, counts)
    cells = np.minimum(scaled.astype(int), counts-1)
    local = scaled-cells
    if method == "P1":
        # Descending fractional coordinates select a path along the body diagonal.
        axes = np.argsort(-local, axis=1)
        fractions = np.take_along_axis(local, axes, axis=1)
        weights = -np.diff(fractions, prepend=1., append=0., axis=1)
        stride = np.cumprod(np.r_[1, counts[:2]+1])
        ids = (cells @ stride)[:, None]+np.cumsum(
            np.column_stack((np.zeros(len(cells), int), stride[axes])), axis=1)
        size = np.prod(counts+1)
    elif method == "Q2":
        stride = np.cumprod(np.r_[1, 2*counts[:0:-1]+1])[::-1]
        ids = (2*cells @ stride)[:, None]+np.indices((3, 3, 3)).reshape(3, -1).T @ stride
        weights = np.einsum("ij,ik,il->ijkl", *map(_shape, 2*local.T-1)).reshape(len(ids), 27)
        size = np.prod(2*counts+1)
    else:
        raise ValueError("expected P1 or Q2")
    return csr_matrix((weights.ravel(), ids.ravel(), np.arange(len(ids)+1)*ids.shape[1]),
                      shape=(len(ids), size))


def _shoe(xyz, motion, p, *, gap_nm=GAP):
    """Signed penetration at quadratic face nodes from the mechanical solve."""
    uz = np.asarray(motion["displacement_m"])[:, 2]
    if "mid_edges" in motion:
        xyz = np.vstack([xyz, xyz[motion["mid_edges"]].mean(axis=1)])
        uz = np.r_[uz, np.asarray(motion["mid_displacement_m"])[:, 2]]
    active = (xyz[:, 2] == 0.) & (xyz[:, 0] >= .018-1e-14)
    ids = np.rint((xyz[active, :2]-[.018, 0.])*[2*p/.002, 4*p/W]).astype(int)
    grid = np.full((2*p+1, 4*p+1), np.nan)
    grid[tuple(ids.T)] = -gap_nm-1e9*uz[active]
    if len(ids) != grid.size or not np.isfinite(grid).all():
        raise ValueError("incomplete shoe trace")
    return grid


def _source(method, counts, xyz, settings, depth, row, *, trace=None):
    p, layers = settings["plane"], settings["layers"]
    if method == "Q2":
        data = brick(SLOPE, **settings, start_nm=0., bath_K=BATH,
                     _temperature=True, _samples=True)
        delta = data["delta_K"]
        if trace is not None:
            trace["penetration_nm"] = data["penetration_nm"].reshape(2*p+1, 4*p+1)
        xy, extra = data["contact_samples"]
        shoe = np.column_stack((xy, np.zeros(len(xy))))
        x, _, wx = _line(10*p, L)
        y, _, wy = _line(2*p, W)
        base = _tensor(x, y) @ xyz[::2*layers+1]
        area = np.kron(wx, wy)
        row.update(coupled_nrad=data["tilt_rad"]*1e9, coupled_W=data["total_W"],
                   coupled_shoe_W=data["shoe_W"], mismatch_nm=data["mismatch_nm"])
    else:
        data = stop_patch.solve(**patch(**settings, bath_K=BATH, depth=depth,
                                        modulus_slope_per_K=SLOPE))
        result = data["result"]
        if not np.array_equal(result["case"]["structure"]["nodes_m"], xyz):
            raise ValueError("unregistered temperature grid")
        fields = result["fields"]
        if trace is not None:
            trace["penetration_nm"] = _shoe(xyz, fields["structure"], p)
        delta = np.asarray(fields["temperature_K"])-300.
        shoe = np.array(data["points_m"])
        extra = (.4*np.array(data["pressure_Pa"])*data["area_weights_m2"]
                 *(basis(shoe, counts, method) @ delta + (300.-BATH)))
        faces = mesh(list(counts), SIZE, "bench")["faces"]["z-"]
        N, w = zip(*_rule())
        base = (np.array(N) @ xyz[faces]).reshape(-1, 3)
        area = np.tile(w, len(faces))*L*W/len(faces)
        a, b = (result["anchors"][key]["mean_displacement_m"][2] for key in ("left", "right"))
        row.update(coupled_nrad=(a-b)/.008*1e9, coupled_shoe_W=data["heat_W"],
                   coupled_W=data["heat_W"]+fields["thermal_baths"][0]["heat_W"],
                   mismatch_Pa=data["max_mismatch_Pa"])
    background = 2500.*area*(basis(base, counts, method) @ delta + (300.-BATH))
    row.update(extra_W=extra.sum(), shoe_W=background[base[:, 0] > .018].sum()+extra.sum())
    return delta, np.vstack((base, shoe)), np.r_[background, extra]


def reverse_layers(counts):
    nx, ny, nz = counts
    return np.arange((nx+1)*(ny+1)*(nz+1)).reshape(nz+1, -1)[::-1].ravel()


def tetra_model(settings, depth, reverse_z):
    model = case(**settings)
    body = model["structure"]
    if reverse_z:
        # Reverse layer IDs and restore orientation. The z- face diagonal
        # is unchanged, so stop triangles and physical anchors stay put.
        ids = reverse_layers((10*settings["plane"], 2*settings["plane"], settings["layers"]))
        body["tetrahedra"] = ids[body["tetrahedra"]][:, [1, 0, 2, 3]].tolist()
    body["stops"][-1]["subdivisions"] = depth
    material = body["materials"][0]
    if material.pop("curve_reference_K") != 300.:
        raise ValueError("expected 300 K reference")
    material["stiffness_law"]["slope_per_K"] = SLOPE
    return model


def _mechanical(target, field, settings, depth, *, trace=None, reverse_z=False, trilinear=False,
                linearization=None, step=None, cut_order=None, tolerance_N=1.e-11):
    if (linearization is not None or step is not None or cut_order is not None) and (not trilinear or target != "P1"):
        raise ValueError("dynamic steps require Q1 temperature with P2 tetrahedra")
    if target == "Q2":
        fixture = Fixture(settings["plane"], settings["layers"], 12,
                          _frozen=(SLOPE, field), _prescribed=True)
        result = fixture.solve(GAP, slope=0., start_nm=0., curve_order=12, _motion=trace)
        return result["tilt_rad"]*1e9
    model = tetra_model(settings, depth, reverse_z)
    body = model["structure"]
    if trilinear:
        from .fixture_trilinear import solve
        counts = (10*settings["plane"], 2*settings["plane"], settings["layers"])
        result = solve(body, field, counts, linearization=linearization, step=step,
                       cut_order=cut_order, tolerance_N=tolerance_N)
    else:
        result = solid.solve(**body, delta_K=field.tolist())
    if trace is not None:
        trace.update({k: result[k] for k in ("displacement_m", "mid_edges", "mid_displacement_m")})
    u = result["displacement_m"]
    i, j = model["metadata"]["probes"]
    if linearization is not None:
        linearization["probe_dofs"] = [3*i+2, 3*j+2]
    return (u[i][2]-u[j][2])/.008*1e9


def study(plane=1, layers=1, depth=2):
    if any(type(n) is not int or n < 1 for n in (plane, layers)) or (
            type(depth) is not int or not 0 <= depth <= 5):
        raise ValueError("positive mesh counts and depth 0..5 required")
    settings = dict(plane=plane, layers=layers, gap_nm=GAP)
    counts = (10*plane, 2*plane, layers)
    grids = {name: assemble(counts, 3)[:2] for name, assemble in (("Q2", _brick), ("P1", _tetra))}
    failures = (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError)
    for source, (nodes, _) in grids.items():
        row = dict(**settings, depth=depth, source=source, targets={})
        try:
            delta, points, power = _source(source, counts, nodes, settings, depth, row)
        except failures as exc:
            row["unresolved"] = str(exc)
            yield row
            continue
        row.update(power_W=power.sum(), moment_Wm=(power @ points[:, :2]).tolist())
        for target, (xyz, K) in grids.items():
            out = row["targets"][target] = {}
            try:
                loads = basis(points, counts, target).T @ power
                top = np.flatnonzero(xyz[:, 2] == D)
                temp = _responses(K, top, -loads)+.1
                frozen = (delta if target == source else
                          at_vertices(delta, xyz, plane, layers) if source == "Q2" else
                          basis(xyz, counts, source) @ delta)
                out.update(power_error_W=loads.sum()-power.sum(),
                           moment_error_Wm=(loads @ xyz[:, :2]-power @ points[:, :2]).tolist(),
                           balance_W=(K[top] @ temp).sum()-power.sum(),
                           max_field_difference_K=np.max(abs(temp-frozen)))
                for label, field in (("temperature", frozen), ("flux", temp)):
                    try:
                        out[label+"_nrad"] = _mechanical(target, field, settings, depth)
                    except failures as exc:
                        out[label+"_unresolved"] = str(exc)
            except failures as exc:
                out["unresolved"] = str(exc)
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", type=int, default=1)
    parser.add_argument("--depth", type=int, default=2)
    for trial in study(**vars(parser.parse_args())):
        print(json.dumps(trial, allow_nan=False), flush=True)
