"""Independent optional scikit-fem thermal Q1 and displacement Q2 plate calculation."""
import json
import math
import numpy as np
import skfem as sk
from skfem.models.poisson import laplace
from skfem.models.elasticity import lame_parameters, linear_elasticity
from skfem.helpers import div


def reference(heat, nx, ny, nz, *, clamp_width_um=0.):
    """Coordinates in micrometres, conductivity W/(µm K), displacement µm."""
    if 32 % nx or 8 % ny or nx % 4 or ny % 2:
        raise ValueError("use aligned optical cells and 15 common pose locations")
    axes = [np.linspace(0, L, n+1) for L,n in zip((1.6,.4,.2),(nx,ny,nz))]
    mesh = sk.MeshHex.init_tensor(*axes)
    thermal = sk.Basis(mesh, sk.ElementHex1(), intorder=4)
    H = sk.asm(laplace, thermal)*150e-6
    fixed = thermal.get_dofs(lambda x: np.isclose(x[0],0))
    # Each square lies in one Q1 face. Midpoint integration of bilinear
    # weights on that square is exact for uniform density.
    centers = 1e6*np.array(heat["points_m"]).T
    powers = np.asarray(heat["power_W"])
    if centers.shape != (3,256) or powers.shape != (256,):
        raise ValueError("expected 32 by 8 optical cells")
    grid = np.array(np.meshgrid((np.arange(32)+.5)*.05,(np.arange(8)+.5)*.05)).reshape(2,-1)
    if not np.allclose(centers[:2], grid, atol=1e-12, rtol=0) or np.any(centers[2]):
        raise ValueError("misaligned optical coordinates")
    q = thermal.probes(centers).T @ powers
    if not np.isclose(q.sum(), heat["total_W"], atol=1e-15, rtol=0):
        raise ValueError("input power mismatch")
    delta = sk.solve(*sk.condense(H,q,D=fixed))
    residual = H @ delta - q
    # End-section integral, with exact Q1 trapezoid weights.
    x,y,z = thermal.doflocs
    weights = np.where(np.isclose(y,0) | np.isclose(y,.4), .5, 1.)
    weights *= np.where(np.isclose(z,0) | np.isclose(z,.2), .5, 1.)
    weights *= np.isclose(x,1.6)
    end_mean = float(np.average(delta, weights=weights))
    # Test the weak balance with x. Its gradient is constant and it
    # vanishes at the thermostat, so the flux first moment fixes this mean.
    expected = float(powers @ centers[0] / (150e-6 * .4 * .2))
    if abs(end_mean - expected) > 1e-8:
        raise ValueError("end temperature disagrees with the heat first moment")
    rejected = -residual[fixed.all()].sum()
    if abs(rejected-q.sum()) > 1e-12:
        raise ValueError("thermal imbalance")

    # A uniform modulus factor cancels with no mechanical load.
    lam, mu = lame_parameters(1.,.27)
    basis = sk.Basis(mesh, sk.ElementVector(sk.ElementHex2()), quadrature=thermal.quadrature)
    K = sk.asm(linear_elasticity(lam,mu),basis)

    @sk.LinearForm
    def expansion(v,w):
        return (3*lam + 2*mu)*2.6e-6*w.temperature*div(v)

    f = sk.asm(expansion, basis, temperature=thermal.interpolate(delta))
    lock = basis.get_dofs(lambda x: np.isclose(x[0],0)).all()
    if clamp_width_um and not np.any(np.isclose(axes[0],clamp_width_um,rtol=0,atol=1e-12)):
        raise ValueError("align the back strip edge with a cell boundary")
    if clamp_width_um:
        # Additional idealized bonded strip at the back face.
        xyz = basis.doflocs
        strip = (xyz[0] <= clamp_width_um+1e-12) & np.isclose(xyz[2],.2)
        lock = np.union1d(lock,np.flatnonzero(strip))
    u = sk.solve(*sk.condense(K,f,D=lock))
    samples = np.array([[.4*i,.2*j,0.] for j in range(3) for i in range(5)])
    displacement = (basis.probes(samples.T) @ u).reshape(3,-1).T
    # Independent best-fit rigid rotation from undeformed to deformed.
    xc = samples-samples.mean(axis=0)
    yc = xc + displacement-displacement.mean(axis=0)
    left, _, right = np.linalg.svd(yc.T @ xc)
    rotation = left @ np.diag([1.,1.,np.linalg.det(left @ right)]) @ right
    return dict(end_mean_K=300+end_mean, shape=[nx,ny,nz], clamp_width_um=clamp_width_um, peak_K=300+float(delta.max()),
                tilt_y_rad=math.atan2(rotation[0,2],rotation[2,2]),
                input_W=float(q.sum()), balance_W=float(rejected-q.sum()))


if __name__ == "__main__":
    from spatial_budget import optics
    heat = optics(8)["heat"]
    for shape in [(4,2,2),(8,4,2),(8,4,4),(16,4,4),(16,8,4)]:
        print(json.dumps(reference(heat,*shape)),flush=True)
    print(json.dumps(reference(heat,16,4,4,clamp_width_um=.1)))
