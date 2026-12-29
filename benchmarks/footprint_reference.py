"""Two support patterns and fixed physical taps on an independent Q2 hex mesh."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import eigsh, spsolve

from os_physics import solve
if __package__:
    from .random_footprints import line
else:
    from random_footprints import line


def fixed_case(n, patch=False, band=(400., 600.), subdivisions=4):
    """Keep the same 3x3 datum and transverse taps even as n changes."""
    case = line(n)
    xyz = np.asarray(case["structure"]["nodes_m"])
    template = line(1)
    ref = np.asarray(template["structure"]["nodes_m"])
    datum = ref[template["exposure"]["datum_nodes"]]
    probes = ref[template["observe"][:6]].reshape(2, 3, 3)
    weights = np.array([.25, .5, .25])
    if patch:
        # Inset both arrays to leave room for the last row.
        probes[1, :, 0] -= .015
        offsets = np.array([-.015, 0., .015])[:, None, None]*[1., 0., 0.]
        probes = (probes[:, None]+offsets).reshape(2, 9, 3)
        weights = np.kron(weights, weights)
    points = np.vstack((probes.reshape(-1, 3), datum))
    ids = [np.flatnonzero(np.max(abs(xyz-p), axis=1) < 1e-12).item() for p in points]
    case["observe"] = ids
    case["exposure"].update(datum_nodes=ids[-9:], footprints=np.pad(
        np.kron(np.eye(2), weights), ((0, 0), (0, 9))).tolist())
    case["cross_spectrum"].update(frequencies_Hz=np.linspace(*band, 3).tolist(),
                                  subdivisions=subdivisions, element_fields=False)
    return case


def hex_system(n, points, grade=.9, stiffness=9.e7, *, x_m=None, yz=None):
    """Assemble Q2 elastic, mass, bed, load and point operators."""
    if __package__:
        from .shutter_reference import sk, inertia, vertical, linear_elasticity, lame_parameters
    else:
        from shutter_reference import sk, inertia, vertical, linear_elasticity, lame_parameters
    ny, nz = (n, n) if yz is None else yz
    axes = [np.linspace(0, length, count+1)
            for length, count in zip((.12, .03, .02), (4*n, ny, nz))]
    if x_m is not None:
        x = np.asarray(x_m, float)
        if (x.ndim != 1 or len(x) < 2 or not np.isfinite(x).all() or
                x[0] != 0 or x[-1] != .12 or np.any(np.diff(x) <= 0)):
            raise ValueError("x_m must span 0 to 0.12 m in increasing order")
        axes[0] = x
    mesh = sk.MeshHex.init_tensor(*axes)
    basis = sk.Basis(mesh, sk.ElementVector(sk.ElementHex2()), intorder=4)
    root = mesh.facets_satisfying(lambda x: np.isclose(x[0], 0))
    free = basis.complement_dofs(basis.get_dofs(facets=root).all(["u^1", "u^2"]))
    face = sk.FacetBasis(mesh, basis.elem, facets=root, intorder=4)
    grid = np.ix_(free, free)
    k = sk.asm(linear_elasticity(*lame_parameters(70e9, .3)), basis)[grid]
    m = sk.asm(inertia, basis)[grid]
    bed = stiffness/(.03*.02)*sk.asm(vertical, face, grade=grade)[grid]
    z = basis.split_indices()[2]
    patterns = np.zeros((basis.N, 2))
    patterns[z, 0] = 1.
    patterns[z, 1] = 2*basis.doflocs[1, z]/.03-1
    patterns = patterns[free]
    load = bed @ patterns
    # Exact moments of a linear stiffness distribution on [-1,1].
    np.testing.assert_allclose(patterns.T @ load/stiffness,
                               [[1., grade/3], [grade/3, 1/3]], atol=1e-13)
    probe = basis.probes(points.T.copy()).tocsr()[:, free]
    return k, m, bed, load, probe


def hex_transfer(n, points, hz, grade=.9, stiffness=9.e7, delay=.0001):
    k, m, bed, load, probe = hex_system(n, points, grade, stiffness)
    first = eigsh(k+bed, M=m, k=1, sigma=0., return_eigenvectors=False)[0]
    samples = []
    for w in 2*np.pi*np.asarray(hz):
        u = spsolve((1+1j*w*2e-6)*k+bed-w*w*m, load)
        u[:, 1] *= np.exp(-1j*w*delay)
        samples.append((probe @ u).reshape(3, len(points), 2).transpose(1, 0, 2))
    return float(np.sqrt(first)/(2*np.pi)), np.asarray(samples)


def reduce(case, hz, transfer):
    """Independent six-column rigid fit, harmonic primitives and direct H S H*."""
    points = np.asarray(case["structure"]["nodes_m"])[case["observe"]]
    exposure = case["exposure"]
    taps = np.asarray(exposure["footprints"])
    centers = taps @ points
    anchor = points[-9:].mean(axis=0)

    def design(x):
        dx, dy, dz = x-anchor
        return [[1, 0, 0, 0, dz, -dy], [0, 1, 0, -dz, 0, dx], [0, 0, 1, dy, -dx, 0]]

    matrix = np.vstack([design(p) for p in points[-9:]])
    sample = np.array([design(p)[2] for p in centers])
    spectrum = case["cross_spectrum"]
    density = (np.array(spectrum["real_m2_Hz"][0])+1j*np.array(spectrum["imag_m2_Hz"][0]))
    a, b, c, d = exposure["windows_s"][0]
    offset = exposure["far_offset_s"]
    rows = []
    means = taps @ transfer[:, :, 2]
    for f, z, u in zip(hz, means, transfer, strict=True):
        iw = 2j*np.pi*f
        root = u[-9:].reshape(-1, 2)
        pose = np.linalg.lstsq(matrix, root, rcond=None)[0]
        error = root-matrix @ pose
        near = (np.exp(iw*b)-np.exp(iw*a))/(iw*(b-a))
        far = (np.exp(iw*(d+offset))-np.exp(iw*(c+offset)))/(iw*(d-c))
        shutter = np.array([near, -far])/(centers[1, 0]-centers[0, 0])
        total = shutter @ z
        rigid = shutter @ sample @ pose
        residual = total-rigid

        def power(x, y):
            return ((x @ density)*np.conj(y)).sum().real

        rows.append([power(total, total), power(rigid, rigid), power(residual, residual),
                     power(rigid, residual), power(error, error)/9])
    rows = np.array(rows)
    variance, rigid, residual, cross, datum = np.diff(hz) @ ((rows[:-1]+rows[1:])/2)
    return dict(rms_rad=float(np.sqrt(variance)), rigid_rad2=float(rigid),
                residual_rad2=float(residual), cross_rad2=float(cross),
                fit_rms_m=float(np.sqrt(datum)), psd_rad2_Hz=rows[:, 0].tolist()), means


def compare(case, n):
    points = np.asarray(case["structure"]["nodes_m"])[case["observe"]]
    result = solve(case)
    hz = np.array(result["frequencies_Hz"])
    first, q = hex_transfer(n, points, hz)
    p = np.array(result["transfer_real"])+1j*np.array(result["transfer_imag"])
    tet, a = reduce(case, hz, p)
    hexa, b = reduce(case, hz, q)
    np.testing.assert_allclose(tet["rms_rad"], result["exposures"][0]["linear_rms_rad"])
    np.testing.assert_allclose(tet["fit_rms_m"], result["datum"]["fit_rms_m"])
    return dict(hz=hz.tolist(), hex_first_Hz=first, tet=tet, hex=hexa,
                max_transfer_difference=abs(a-b).max(axis=0).tolist(),
                max_phase_difference_rad=abs(np.angle(a*b.conj())).max(axis=0).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--patch", action="store_true")
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.n < 1:
        parser.error("n must be positive")
    setup = fixed_case(args.n, args.patch)
    print(json.dumps(setup if args.emit else compare(setup, args.n), allow_nan=False))
