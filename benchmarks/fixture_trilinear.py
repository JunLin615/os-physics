"""Q1 temperature on each mechanical brick, independent of the P2 diagonal."""
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.special import roots_jacobi

from os_physics import solid, _rollers, _sparse, _stops


@lru_cache(maxsize=1)
def _rule():
    # P2 strain times E(T) times integrated linear alpha(T) has degree
    # at most 1 + 3 + 6. Absorb the collapsed cube Jacobian in Jacobi.
    points, weights = [], []
    for exponent in (2, 1, 0):
        x, w = roots_jacobi(6, exponent, 0)
        points.append((x+1)/2)
        weights.append(w/w.sum())
    a, b, c = (t.ravel() for t in np.meshgrid(*points, indexing="ij"))
    bary = np.column_stack([a, (1-a)*b, (1-a)*(1-b)*c, (1-a)*(1-b)*(1-c)])
    return bary, np.einsum("i,j,k->ijk", *weights).ravel()


_CORNERS = np.indices((2, 2, 2)).reshape(3, -1).T


def weights(local):
    factors = np.where(_CORNERS, np.asarray(local)[..., None, :], 1-np.asarray(local)[..., None, :])
    return factors.prod(axis=-1)


def corners(counts, origin):
    nx, ny, _ = counts
    return origin + _CORNERS @ np.array([1, nx+1, (nx+1)*(ny+1)])


def element(grad, volume, D, material, offsets, temperatures, *, reference=None, direction=None):
    """Integrate with the four vertex values of the affine P2 strain operator."""
    bary, w = _rule()
    Q = weights(bary @ offsets)
    theta = Q @ temperatures
    factor = volume*w*(1+material["stiffness_law"]["slope_per_K"]*theta)
    strain = theta*(material["alpha_per_K"]+.5*material["alpha_law"]["slope_per_K2"]*theta)
    thermal = factor*strain
    if direction is not None and reference is not None:
        raise ValueError("choose a finite change or a direction")
    if direction is not None:
        slope = material["stiffness_law"]["slope_per_K"]
        a, b = material["alpha_per_K"], .5*material["alpha_law"]["slope_per_K2"]
        change = Q @ direction
        factor = volume*w*slope*change
        thermal = volume*w*change*(a+2*(b+a*slope)*theta+3*b*slope*theta**2)
    if reference is not None:
        # Difference of E times integrated expansion. Interpolate the
        # nodal difference directly so the small signal survives.
        old = Q @ reference
        change = Q @ (temperatures-reference)
        slope = material["stiffness_law"]["slope_per_K"]
        a, b = material["alpha_per_K"], .5*material["alpha_law"]["slope_per_K2"]
        factor = volume*w*slope*change
        thermal = volume*w*change*(a+(b+a*slope)*(theta+old)
                                  +b*slope*(theta**2+theta*old+old**2))
    ops = solid._quadratic_B(grad, np.eye(4))
    moment = (bary.T*factor) @ bary
    block = ops.reshape(24, 30).T @ np.kron(moment, D) @ ops.reshape(24, 30)
    load = np.einsum("i,ijk,j->k", bary.T @ thermal, ops, D[:, :3].sum(axis=1))
    return block, load


def assemble(body, field, counts, *, reference=None, direction=None):
    """Assemble values, finite changes or directional derivatives on one mesh."""
    if direction is not None and (direction.shape != field.shape or not np.isfinite(direction).all()):
        raise ValueError("finite direction on the temperature grid required")

    material, = body["materials"]
    for law in ("alpha_law", "stiffness_law"):
        lo, hi = material[law]["range_delta_K"]
        if not np.all((field >= lo) & (field <= hi)) or (
                reference is not None and not np.all((reference >= lo) & (reference <= hi))):
            raise ValueError("outside fixture material table")
    xyz = np.asarray(body["nodes_m"])
    cells = np.asarray(body["tetrahedra"])
    edges = sorted({tuple(sorted(pair)) for cell in cells for pair in combinations(cell, 2)})
    mapping = {edge: i for i, edge in enumerate(edges, len(xyz))}
    load = np.zeros(3*(len(xyz)+len(edges)))
    fixed = set(body["fixed"])
    fixed.update(3*i+j for (a,b), i in mapping.items() for j in range(3)
                 if 3*a+j in fixed and 3*b+j in fixed)
    indices, blocks, volumes = [], [], []
    for cell in cells:
        x = xyz[cell]
        matrix = x[1:]-x[0]
        grad = np.linalg.inv(matrix).T
        grad = np.vstack((-grad.sum(axis=0), grad))
        volume = abs(np.linalg.det(matrix))/6
        D = solid._constitutive(material["E_Pa"], material["nu"], None)
        offsets = (x > x.min(axis=0)).astype(int)
        # Index the brick by its lower corner, even when it is outside this tetrahedron.
        nx, ny, _ = counts
        origin = cell[0]-offsets[0] @ [1, nx+1, (nx+1)*(ny+1)]
        ids = corners(counts, origin)
        block, force = element(grad, volume, D, material, offsets, field[ids],
                               reference=None if reference is None else reference[ids],
                               direction=None if direction is None else direction[ids])
        mids = [mapping[tuple(sorted(pair))] for pair in combinations(cell, 2)]
        dofs = (3*np.r_[cell, mids][:, None]+np.arange(3)).ravel()
        load[dofs] += force
        indices.append(dofs)
        blocks.append(block)
        volumes.append(volume)
    stiffness = _sparse.matrix(indices, blocks, load.size)
    return stiffness, load, xyz, cells, edges, indices, volumes, fixed


def solve(body, field, counts, *, linearization=None, step=None, cut_order=None, tolerance_N=1.e-11):
    """Synthetic fixture only. No applied forces apart from thermal strain and stops."""
    stiffness, load, xyz, cells, edges, indices, volumes, fixed = assemble(body, field, counts)
    u = np.zeros_like(load)
    free = np.setdiff1d(np.arange(u.size), list(fixed))
    if step is not None:
        if linearization is not None:
            raise ValueError("choose initial equilibrium or dynamic step")
        u = step(dict(bulk=stiffness, force=load))
    else:
        tangent, _ = _rollers.project((), len(xyz), edges, free, u)
        _stops.equilibrium(body["stops"], xyz, cells, edges, stiffness, load, u, tangent,
                           "check fixture restraints and conditioning")
    if linearization is not None or (step is None and cut_order is not None):
        from scipy.sparse import diags
        from os_physics.solid_modes import _quadratic_mass
        B, area, _, patches = _stops._samples(body["stops"], xyz, cells, edges, len(u))
        gaps = np.zeros_like(area)
        bilateral = np.zeros(len(area), bool)
        for s, _, k, gap, one_way in patches:
            area[s] *= k
            gaps[s] = gap
            bilateral[s] = not one_way
        if cut_order is not None:
            from .fixture_pressure import cut_law, equilibrium
            trace, *settings = cut_law(xyz, edges, counts[0]//10, body["stops"][-1], cut_order)
            law = (trace[:, free], *settings)
            support = B.T @ diags(area*bilateral)
            matrix = (stiffness+support @ B)[free][:, free]
            rhs = (load+support @ gaps)[free]
            u[free], jac, residual, stop_N, updates = equilibrium(
                law, matrix, rhs, 0., 1., u[free], 16, tolerance_N)
        active = bilateral | (B @ u > gaps)
    if linearization is not None:
        mass = _sparse.matrix(indices, np.asarray(volumes)[:, None, None]*_quadratic_mass(), len(u))
        linearization.update(stiffness=stiffness+B.T @ diags(area*active) @ B,
                             volume=mass, free=free, B=B, gaps=gaps, active=active,
                             bilateral=bilateral, initial=u, bulk=stiffness,
                             force=load, springs=area)
        if cut_order is not None:
            from scipy.sparse import csr_matrix
            embed = csr_matrix((np.ones(len(free)), (free, np.arange(len(free)))),
                               shape=(len(u), len(free)))
            linearization.update(cut_law=law, tolerance_N=tolerance_N, initial_stop_N=stop_N,
                                 initial_residual_N=float(np.max(abs(residual))), initial_updates=updates,
                                 stiffness=stiffness+support @ B+embed @ jac @ embed.T)
    motion = u.reshape(-1, 3)
    return dict(displacement_m=motion[:len(xyz)], mid_edges=np.asarray(edges),
                mid_displacement_m=motion[len(xyz):])
