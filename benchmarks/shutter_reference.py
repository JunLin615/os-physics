"""Independent Q2 displacement and fixed-duration shutter comparison."""
import json

import numpy as np
from scipy.sparse.linalg import eigsh, spsolve
import skfem as sk
from skfem.helpers import dot
from skfem.models.elasticity import lame_parameters, linear_elasticity

if __package__:
    from .shutter import exposure
    from .sparse_sweep import cantilever
else:
    from shutter import exposure
    from sparse_sweep import cantilever
from os_physics import solve
from os_physics.solid_modes import _sparse_system


@sk.BilinearForm
def inertia(u, v, w):
    return 2700*dot(u, v)


@sk.BilinearForm
def vertical(u, v, w):
    return (1 + w.grade*(2*w.x[1]/.03-1))*u[2]*v[2]


def responses(n, frequencies, spring_N_m=None, modes=1, grade=0., *,
              tet=None, linear=False, retune_Hz=None):
    shape = (4*n, n, n)
    axes = [np.linspace(0, length, count+1)
            for length, count in zip((.12,.03,.02), shape)]
    if tet is None:
        if linear:
            axes = [np.linspace(0, axis[-1], 2*len(axis)-1) for axis in axes]
        mesh = sk.MeshHex.init_tensor(*axes)
        element = sk.ElementHex1() if linear else sk.ElementHex2()
    else:
        mesh = sk.MeshTet(np.array(tet["nodes_m"]).T.copy(),
                          np.array(tet["tetrahedra"]).T.copy())
        element = sk.ElementTetP1()
    basis = sk.Basis(mesh, sk.ElementVector(element), intorder=4)
    K = sk.asm(linear_elasticity(*lame_parameters(70e9,.3)), basis)
    M = sk.asm(inertia, basis)
    root = mesh.facets_satisfying(lambda x: np.isclose(x[0], 0))
    support = basis.get_dofs(facets=root)
    if spring_N_m is None:
        fixed = support.all()
    else:
        fixed = support.all(["u^1", "u^2"])
        face = sk.FacetBasis(mesh, basis.elem, facets=root, intorder=4)
        S = (spring_N_m/(.03*.02))*sk.asm(vertical, face, grade=float(grade))
    free = basis.complement_dofs(fixed)
    base = np.zeros(basis.N)
    base[basis.split_indices()[2]] = 1.e-6
    if not np.isclose(base @ (M @ base)*1.e12, .12*.03*.02*2700):
        raise ValueError("check consistent mass and component ordering")
    probe = basis.probes(np.array([[.03,.12],[.015,.015],[.02,.02]]))
    grid = np.ix_(free,free)
    k, m = K[grid], M[grid]
    total = k
    if spring_N_m is not None:
        if not np.isclose(base @ (S @ base)*1.e12, spring_N_m):
            raise ValueError("check root spring integral")
        total = k + S[grid]
    w2, phi = eigsh(total, M=m, k=modes, sigma=0.)
    if retune_Hz is not None:
        # Only change the first undamped eigenvalue in the moving frame.
        # The original stiffness-proportional loss and base forcing stay fixed.
        i = np.argmin(w2)
        shift = (2*np.pi*retune_Hz)**2 - w2[i]
        p = m @ phi[:, i]
    spectrum = np.sqrt(np.sort(w2))/(2*np.pi)
    for f in frequencies:
        w = 2*np.pi*f
        u = base.astype(complex)
        operator = total + (1j*w*2e-6)*k - w*w*m
        load = w*w*(M @ base)[free]
        if retune_Hz is None:
            u[free] += spsolve(operator, load)
        else:
            # Sherman-Morrison update for A + shift p p^T.
            x, y = spsolve(operator, np.column_stack((load, p))).T
            u[free] += x - y*(shift*(p @ x)/(1 + shift*(p @ y)))
        z = (probe @ u).reshape(3,2)[2]
        yield spectrum, z


def reference(n, frequencies, spring_N_m=None):
    for spectrum, z in responses(n, frequencies, spring_N_m):
        yield float(spectrum[0]), z


def comparison(n, frequencies):
    structure = cantilever((8*n, 2*n, 2*n))["structure"]
    _, k, m, _, _ = _sparse_system(**structure)
    w2 = eigsh(k, M=m, k=1, sigma=0., return_eigenvectors=False)[0]
    for f, (mode, z) in zip(frequencies, reference(n, frequencies)):
        case = exposure(n, f)
        linear = np.array([complex(*case[key]["tones"][0][1:]) for key in ("near","far")])
        readings = [row["reading_rad"] for row in solve(case)["exposures"]]
        def average(value, t):
            # Endpoint difference of the exact harmonic primitive.
            w = 2*np.pi*f
            dt = .00025
            return (value*(np.exp(1j*w*(t+dt))-np.exp(1j*w*t))/(1j*w*dt)).real
        angles = [np.arctan2(average(z[0],0)-average(z[1],t),.09) for t in (0,.00025)]
        yield dict(n=n, frequency_Hz=f, hex_first_Hz=mode,
                   tet_first_Hz=float(np.sqrt(w2)/(2*np.pi)),
                   hex_amplitude_m=abs(z).tolist(), hex_phase_rad=np.angle(z).tolist(),
                   complex_error_m=abs(z-linear).tolist(), tet_rad=readings[:2],
                   hex_rad=[float(a) for a in angles])


if __name__ == "__main__":
    for n in (1,2,3):
        for row in comparison(n, [500,1000,1200]):
            print(json.dumps(row), flush=True)
