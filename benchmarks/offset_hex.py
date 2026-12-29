"""Independent vector Q2 mechanics on the saved tetrahedral temperature field."""
import json
import sys
from pathlib import Path

import numpy as np
import skfem as sk
from skfem.helpers import div, dot
from skfem.models.elasticity import linear_elasticity

from os_physics import solve


def comparison(n=2, bias=.001, mismatch=.1):
    from benchmarks.offset_mirror import offset

    result = solve(offset(n, bias, mismatch))
    model = result["case"]["structure"]
    tet = sk.MeshTet(np.array(model["nodes_m"]).T, np.array(model["tetrahedra"]).T)
    temp = sk.Basis(tet, sk.ElementTetP1()).interpolator(
        np.asarray(result["fields"]["temperature_K"])-300)
    m = result["anchors"]["heater"]["mirror"]
    base = np.array([m["path_gradient"][1]*1e6, m["residual_rms_m"]*1e9])
    for axial, transverse, order in [(n,n,4), (n,n,8), (2*n,n,4), (n,2*n,4)]:
        h = mechanics(temp, axial, transverse, order, mismatch)
        yield dict(axial=axial, transverse=transverse, quadrature=order,
                   tet_ppm_nm=base.tolist(), hex_ppm_nm=h.tolist(),
                   tet_minus_hex_ppm_nm=(base-h).tolist())


def mechanics(temp, axial, transverse, order, mismatch, materials=None, traction=None):
    """SI. Optional end-face affine traction returns unloaded and loaded rows."""
    if materials is None:
        materials = dict(A=dict(E_Pa=1e9, nu=0, alpha_per_K=1e-5),
                         B=dict(E_Pa=2e9, nu=0, alpha_per_K=2e-5))
    yz = np.linspace(0., .01, transverse+1)
    mesh = sk.MeshHex.init_tensor(np.linspace(0., .02, 2*axial+1), yz, yz)
    elem = sk.ElementVector(sk.ElementHex2())

    @sk.BilinearForm
    def spring(u, v, w):
        return 1e11*(1+w.sign*mismatch)*dot(u, v)

    @sk.LinearForm
    def thermal(v, w):
        return w.stress*div(v)

    K, f = 0., 0.
    for sign, key in [(-1, "A"), (1, "B")]:
        m = materials[key]
        E, nu = m["E_Pa"], m["nu"]
        mu = E/(2*(1+nu))
        lam = 2*mu*nu/(1-2*nu)
        ids = mesh.elements_satisfying(lambda x: sign*(x[0]-.01) > 0)
        region = sk.Basis(mesh, elem, elements=ids, intorder=4)
        K += sk.asm(linear_elasticity(lam, mu), region)
        load = region if order == 4 else sk.Basis(mesh, elem, elements=ids, intorder=order)
        x = load.global_coordinates()
        rise = temp(x.reshape(3, -1)).reshape(x.shape[1:])
        strain = m.get("alpha_per_K", 0.)*rise
        if "alpha_law" in m:
            law = m["alpha_law"]
            lo, hi = law["range_delta_K"]
            if rise.min() < lo or rise.max() > hi:
                raise ValueError("temperature outside alpha_law range")
            strain += .5*law["slope_per_K2"]*rise**2
        f += sk.asm(thermal, load, stress=(3*lam+2*mu)*strain)
        facets = mesh.facets_satisfying(
            lambda x: (x[0] < .01) & np.isclose(x[1], .005*(1+sign)), boundaries_only=True)
        patch = sk.FacetBasis(mesh, elem, facets=facets, intorder=4)
        np.testing.assert_allclose(patch.dx.sum(), 1e-4, rtol=1e-12)
        K += sk.asm(spring, patch, sign=sign)
    ids = mesh.facets_satisfying(lambda x: np.isclose(x[0], .02), boundaries_only=True)
    face = sk.FacetBasis(mesh, elem, facets=ids, intorder=4)
    np.testing.assert_allclose(face.dx.sum(), 1e-4, rtol=1e-12)
    if traction is None:
        return aperture(face, sk.solve(K, f))
    from scipy.sparse.linalg import splu

    @sk.LinearForm
    def surface(v, w):
        r = w.x - np.array(traction["origin_m"])[:, None, None]
        value = np.array(traction["value_Pa"])[:, None, None]
        return dot(value + np.einsum("ij,jkl->ikl", traction["gradient_Pa_m"], r), v)

    extra = sk.asm(surface, face)
    factor = splu(K.tocsc())
    return [aperture(face, factor.solve(load), both=True) for load in (f, f+extra)]


def aperture(face, u, both=False):
    path = -2*face.interpolate(u)[0]
    y, z = face.global_coordinates()[1:]-.005
    # Orthogonal plane projection over the square, variance W²/12.
    weights = face.dx/1e-4
    piston = np.sum(weights*path)
    gy, gz = [12e4*np.sum(weights*path*s) for s in (y, z)]
    residual = path-piston-gy*y-gz*z
    rms = np.sqrt(np.sum(weights*residual**2))*1e9
    if both:
        return np.array([gy*1e6, gz*1e6, rms])
    np.testing.assert_allclose(gz, 0., atol=1e-13)
    return np.array([gy*1e6, rms])


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    for row in comparison():
        print(json.dumps(row, allow_nan=False))
