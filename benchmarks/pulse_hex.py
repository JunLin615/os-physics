"""Independent Q1 heat and Q2 mechanics for the offset mirror benchmark."""
import json
from pathlib import Path
import sys

import numpy as np
import skfem as sk
from scipy.interpolate import RegularGridInterpolator
from skfem.helpers import dot, grad


@sk.LinearForm
def balance(v, w):
    return w.storage*v + w.k*dot(w.T.grad, grad(v))


@sk.BilinearForm
def tangent(u, v, w):
    return w.rate*u*v + dot(w.k*grad(u) + w.dk*u*w.T.grad, grad(v))


def weights(nodes, center, width):
    """Exact mean of the linear hat functions on a covered interval."""
    a, b = center-width/2, center+width/2
    if width <= 0 or a < nodes[0]-1e-15 or b > nodes[-1]+1e-15:
        raise ValueError("fully covered source required")
    left, right = np.maximum(nodes[:-1], a), np.minimum(nodes[1:], b)
    length = np.maximum(0., right-left)
    high = length*((left+right)/2-nodes[:-1])/np.diff(nodes)
    return (np.r_[length-high, 0.] + np.r_[0., high])/width


def pulse(t, axial, transverse):
    """Two 10 mm bonded cubes, x-only initial ramp and one yz rectangle."""
    x = np.linspace(0., .02, 2*axial+1)
    y = z = np.linspace(0., .01, transverse+1)
    mesh = sk.MeshHex.init_tensor(x, y, z)
    elem = sk.ElementHex1()
    regions = {}
    for sign, key in [(-1, "A"), (1, "B")]:
        ids = mesh.elements_satisfying(lambda p: sign*(p[0]-.01) > 0)
        regions[key] = sk.Basis(mesh, elem, elements=ids, intorder=4)
    facets = mesh.facets_satisfying(lambda p: np.isclose(p[0], .02), boundaries_only=True)
    face = sk.FacetBasis(mesh, elem, facets=facets, intorder=4)
    grid = np.empty((len(x), len(y), len(z)), int)
    grid[tuple(np.searchsorted(a, p) for a, p in zip((x,y,z), face.doflocs))] = np.arange(face.N)
    data = t["absorption"]
    (cx, cy, cz), = data["points_m"]
    (dx, dy, dz), (ex, ey, ez) = data["cell_edges_m"]
    if not np.isclose(cx, .02) or any((dx, dy, ex, ez)):
        raise ValueError("end-face z and y edges required")
    power, = data["power_W"]
    load = np.zeros(face.N)
    load[grid[-1]] = power*np.outer(weights(y, cy, abs(ey)), weights(z, cz, abs(dz)))
    np.testing.assert_allclose(load.sum(), power, atol=1e-14, rtol=1e-13)
    bath, rad = t["thermal_baths"]["heater"], t["radiation"]["heater"]
    h, e = bath["h_W_m2K"], rad["emissivity"]*5.670374419e-8
    cap, cond = t["capacity_law"], t["conductivity_law"]
    initial = t["initial_K"]
    T = np.interp(face.doflocs[0], initial["axes_m"]["x"], initial["values_K"])
    fixed, free = grid[0].ravel(), grid[1:].ravel()
    np.testing.assert_allclose(T[fixed], t["fixed_K"]["support"])
    history, errors = [T[grid]], []
    for dt, scale in zip(np.diff(t["times_s"]), t["power_scale"], strict=True):
        old = T.copy()
        for _ in range(12):
            s = face.interpolate(T)
            loss = h*(s-bath["bath_K"]) + e*(s**4-rad["surroundings_K"]**4)
            r = sk.asm(sk.LinearForm(lambda v, w: loss*v), face) - scale*load
            J = sk.asm(sk.BilinearForm(lambda u, v, w: (h+4*e*s**3)*u*v), face)
            for key, region in regions.items():
                for law in (cap, cond):
                    lo, hi = law["range_K"][key]
                    local = T[region.element_dofs]
                    if local.min() < lo or local.max() > hi:
                        raise ValueError("temperature outside material range")
                a, b = region.interpolate(old), region.interpolate(T)
                dk = cond["slope_W_mK2"][key]
                k = t["conductivity_W_mK"][key] + dk*(b-cond["reference_K"][key])
                dc = cap["slope_J_m3K2"][key]
                c = t["capacity_J_m3K"][key] + dc*(b-cap["reference_K"][key])
                storage = (b-a)*(c-.5*dc*(b-a))/dt
                r += sk.asm(balance, region, T=b, k=k, storage=storage)
                J += sk.asm(tangent, region, T=b, k=k, dk=dk, rate=c/dt)
            if np.linalg.norm(r[free], 1)*dt < 1e-11:
                errors.append(float(r[free].sum()*dt))
                break
            T[free] -= sk.solve(J[free][:, free], r[free])
        else:
            raise ArithmeticError("heat balance did not converge")
        history.append(T[grid])
    return dict(axes_m=[x.tolist(), y.tolist(), z.tolist()], times_s=t["times_s"],
                temperature_K=np.array(history).tolist(), imbalance_J=errors)


def compare(n=2, steps=4, fields=False):
    from benchmarks.offset_mirror import offset
    from benchmarks.offset_hex import mechanics
    from os_physics import solve
    case = offset(n, mismatch=.1, steps=steps)
    tet = solve(case)
    m = tet["anchors"]["heater"]["mirror"]
    base = np.array([m["path_gradient"][1]*1e6, m["residual_rms_m"]*1e9])
    for count in (n, 2*n, 4*n):
        ref = pulse(case["thermal"], count, count)
        interp = RegularGridInterpolator(ref["axes_m"], np.array(ref["temperature_K"][-1]))
        delta = interp(tet["case"]["structure"]["nodes_m"]) - tet["fields"]["temperature_K"]
        h = mechanics(lambda x: interp(x.T)-300, n, n, 8, .1)
        row = dict(thermal=count, mechanical=n, steps_per_phase=steps,
                   max_node_difference_K=float(np.max(np.abs(delta))),
                   max_imbalance_J=max(map(abs, ref["imbalance_J"])),
                   tet_ppm_nm=base.tolist(), hex_ppm_nm=h.tolist(),
                   tet_minus_hex_ppm_nm=(base-h).tolist())
        if fields:
            row["thermal_fields"] = ref
        yield row


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for result in compare(fields="--fields" in sys.argv):
        print(json.dumps(result, allow_nan=False))
