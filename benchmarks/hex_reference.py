"""Independent optional scikit-fem thermal Q1 and displacement Q2 plate calculation."""
import json
import math
from time import perf_counter
import numpy as np
import skfem as sk
from skfem.models.poisson import laplace
from skfem.models.elasticity import lame_parameters, linear_elasticity
from skfem.helpers import div, dot


YOUNG_PA = 130e9


def reference(heat, nx, ny, nz, *, clamp_width_um=0., stiffness_N_m3=None,
              root_splits=1):
    return next(sweep(heat, nx, ny, nz, [(clamp_width_um, stiffness_N_m3)],
                      root_splits=root_splits))


def sweep(heat, nx, ny, nz, supports, *, root_splits=1, root_stiffness_N_m3=None,
          shear_ratio=1.):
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

    # Split only the mechanical grid near the root. Q1 interpolation
    # onto a nested grid preserves the entire discrete thermal field.
    if not isinstance(root_splits, int) or root_splits < 1:
        raise ValueError("root_splits must be a positive integer")
    if root_splits > 1:
        axes[0] = np.concatenate([
            np.linspace(left, right, root_splits if left < .4 else 1, endpoint=False)
            for left, right in zip(axes[0], axes[0][1:])] + [axes[0][-1:]])
        mesh = sk.MeshHex.init_tensor(*axes)
        nested = sk.Basis(mesh, sk.ElementHex1(), intorder=4)
        delta = thermal.probes(nested.doflocs) @ delta
        thermal = nested

    if not 0 <= shear_ratio < np.inf:
        raise ValueError("use a nonnegative finite shear ratio")
    supports = list(supports)
    for width, stiffness in supports:
        validate_support(axes[0], width, stiffness)
        if width and stiffness is None and shear_ratio != 1:
            raise ValueError("directional support requires a finite backing stiffness")

    # Normalize stresses by E. For a spring traction -k u, with u in
    # micrometres, the normalized coefficient is k * 1e-6 / E.
    lam, mu = lame_parameters(1.,.27)
    basis = sk.Basis(mesh, sk.ElementVector(sk.ElementHex2()), quadrature=thermal.quadrature)
    K = sk.asm(linear_elasticity(lam,mu),basis)

    @sk.LinearForm
    def expansion(v,w):
        return (3*lam + 2*mu)*2.6e-6*w.temperature*div(v)

    f = sk.asm(expansion, basis, temperature=thermal.interpolate(delta))
    lock = basis.get_dofs(lambda x: np.isclose(x[0],0)).all()
    if root_stiffness_N_m3 is not None:
        k = root_stiffness_N_m3
        if not 0 < k < np.inf:
            raise ValueError("root stiffness must be finite and positive")
        facets = mesh.facets_satisfying(lambda x: np.isclose(x[0], 0.), boundaries_only=True)
        face = sk.FacetBasis(mesh, basis.elem, facets=facets, intorder=4)
        mass = sk.asm(surface_mass, face)
        if not np.isclose(mass.sum(), 3 * .4 * .2, rtol=1e-10, atol=0):
            raise ValueError("root area mismatch")
        K = K + mass * (k * 1e-6 / YOUNG_PA)
        lock = np.array([], dtype=int)
    samples = np.array([[.4*i,.2*j,0.] for j in range(3) for i in range(5)])
    probe = basis.probes(samples.T)
    strip_matrices = {}
    for width, stiffness in supports:
        matrix, fixed_dofs = support(mesh, basis, K, lock, width, stiffness, strip_matrices, shear_ratio)
        system = sk.condense(matrix, f, D=fixed_dofs)
        start = perf_counter()
        u = sk.solve(*system)
        elapsed = perf_counter() - start
        displacement = (probe @ u).reshape(3,-1).T
        yield dict(end_mean_K=300+end_mean, shape=[nx,ny,nz], clamp_width_um=width,
                   root_stiffness_N_m3=root_stiffness_N_m3, stiffness_N_m3=stiffness, peak_K=300+float(delta.max()),
                   root_splits=root_splits, shear_ratio=shear_ratio, mechanical_nx=len(axes[0])-1,
                   free_dofs=system[0].shape[0], nnz=system[0].nnz, solve_s=elapsed,
                   load_work_J=float(f @ u) * YOUNG_PA * 1e-18, tilt_y_rad=tilt(samples, displacement),
                   input_W=float(q.sum()), balance_W=float(rejected-q.sum()))


@sk.BilinearForm
def surface_mass(u, v, w):
    return dot(u, v)


def validate_support(x_axis, width, stiffness):
    if width < 0 or not np.any(np.isclose(x_axis, width, rtol=0, atol=1e-12)):
        raise ValueError("align the back strip edge with a cell boundary")
    if stiffness is not None and (not math.isfinite(stiffness) or stiffness < 0):
        raise ValueError("expected finite nonnegative stiffness")


def support(mesh, basis, K, lock, width, stiffness, strip_matrices, shear_ratio):
    if width == 0 or stiffness == 0:
        return K, lock
    facets = mesh.facets_satisfying(
        lambda x: np.isclose(x[2], .2) & (x[0] < width), boundaries_only=True)
    if stiffness is None:
        return K, np.union1d(lock, basis.get_dofs(facets=facets).all())
    if width not in strip_matrices:
        matrix = strip_mass(mesh, basis, facets, width)
        if shear_ratio != 1.:
            # This reference strip lies on z = 0.2. Its vector mass
            # couples only equal displacement components.
            scale = np.ones(basis.N)
            for indices in basis.split_indices()[:2]:
                scale[indices] = shear_ratio
            matrix = matrix.multiply(scale[:, None]).tocsr()
        strip_matrices[width] = matrix
    return K + (stiffness * 1e-6 / YOUNG_PA) * strip_matrices[width], lock


def strip_mass(mesh, basis, facets, width):
    face = sk.FacetBasis(mesh, basis.elem, facets=facets, intorder=4)
    mass = sk.asm(surface_mass, face)
    # Unit translation in each of three directions integrates to 3A.
    if not np.isclose(mass.sum(), 3 * width * .4, rtol=1e-10, atol=0):
        raise ValueError("support area mismatch")
    # A quadratic trial displacement probes both location and quadrature.
    trial = basis.doflocs[0]**2
    if not np.isclose(trial @ (mass @ trial), 3 * .4 * width**5 / 5, rtol=1e-10, atol=0):
        raise ValueError("support fourth moment mismatch")
    return mass


def tilt(samples, displacement):
    # Independent best-fit rigid rotation from undeformed to deformed.
    xc = samples-samples.mean(axis=0)
    yc = xc + displacement-displacement.mean(axis=0)
    left, _, right = np.linalg.svd(yc.T @ xc)
    rotation = left @ np.diag([1.,1.,np.linalg.det(left @ right)]) @ right
    return math.atan2(rotation[0,2],rotation[2,2])


if __name__ == "__main__":
    from spatial_budget import optics
    heat = optics(8)["heat"]
    for shape in [(4,2,2),(8,4,2),(8,4,4),(16,4,4),(16,8,4)]:
        print(json.dumps(reference(heat,*shape)),flush=True)
    print(json.dumps(reference(heat,16,4,4,clamp_width_um=.1)))
