"""Small dense, constant-strain tetrahedral thermoelasticity."""
import numpy as np


def _element(x, E_Pa, nu, alpha_per_K=0, rho_kg_m3=0):
    if E_Pa <= 0 or not -1 < nu < .5 or rho_kg_m3 < 0:
        raise ValueError("check E_Pa, nu, rho_kg_m3")
    edges = x[1:] - x[0]
    if np.linalg.matrix_rank(edges) != 3:
        raise ValueError("degenerate tetrahedron")
    volume = abs(np.linalg.det(edges)) / 6
    grad = np.linalg.inv(edges).T
    grad = np.vstack((-grad.sum(axis=0), grad))
    B = np.zeros((6, 12))
    for i in range(3):
        B[i, i::3] = grad[:, i]
        j = (i+1) % 3
        B[i+3, i::3] = grad[:, j]
        B[i+3, j::3] = grad[:, i]
    mu = E_Pa / (2*(1+nu))
    D = np.diag([2*mu]*3 + [mu]*3)
    D[:3, :3] += 2*mu*nu / (1-2*nu)
    return volume, B, D, alpha_per_K, rho_kg_m3


def solve(nodes_m, tetrahedra, materials, material_ids, fixed, frame,
          loads_N=None, gravity_m_s2=(0,0,0), delta_K=None, tractions=()):
    """Centroid stress in xx, yy, zz, xy, yz, zx order. DOFs xyz per node."""
    x = np.asarray(nodes_m, float)
    cells = np.asarray(tetrahedra)
    n = len(x)
    if not frame or x.shape != (n,3) or not n or not np.isfinite(x).all():
        raise ValueError("need named frame and finite xyz nodes")
    if (cells.shape != (len(cells),4) or not cells.size or cells.dtype.kind not in "iu"
            or cells.min() < 0 or cells.max() >= n or len(cells) != len(material_ids)
            or len(np.unique(np.sort(cells, axis=1), axis=0)) != len(cells)):
        raise ValueError("provide unique four-node cells and matching material_ids")
    delta = np.zeros(n) if delta_K is None else np.asarray(delta_K, float)
    f = np.zeros_like(x) if loads_N is None else np.array(loads_N, float)
    g = np.asarray(gravity_m_s2, float)
    if delta.shape != (n,) or f.shape != x.shape or g.shape != (3,):
        raise ValueError("provide one delta_K and one xyz load per node, xyz gravity")
    if any(type(i) is not int or not 0 <= i < 3*n for i in fixed):
        raise ValueError("fixed requires zero-based xyz DOFs")
    for face, traction in tractions:
        ids = np.asarray(face)
        if (ids.shape != (3,) or ids.dtype.kind not in "iu" or len(set(face)) != 3
                or np.count_nonzero(np.isin(cells, ids).sum(axis=1)==3) != 1
                or np.shape(traction) != (3,)):
            raise ValueError("traction needs an exterior triangle and xyz Pa")
        a,b,c = x[ids]
        f[ids] += np.asarray(traction) * np.linalg.norm(np.cross(b-a, c-a)) / 6
    K = np.zeros((3*n, 3*n))
    records = []
    for ids, mid in zip(cells, material_ids):
        if type(mid) is not int or not 0 <= mid < len(materials):
            raise ValueError("invalid material index")
        V,B,D,alpha,rho = _element(x[ids], **materials[mid])
        if g.any() and not rho:
            raise ValueError("gravity requires positive rho_kg_m3")
        dofs = (3*ids[:, None]+np.arange(3)).ravel()
        strain = alpha * delta[ids].mean() * np.array([1,1,1,0,0,0])
        K[np.ix_(dofs,dofs)] += V * B.T @ D @ B
        f[ids] += V * ((B.T @ D @ strain).reshape(4,3) + rho*g/4)
        records.append((dofs,B,D,strain,V))
    free = np.setdiff1d(np.arange(3*n), fixed)
    u = np.zeros(3*n)
    if len(free):
        A = K[np.ix_(free,free)]
        if np.linalg.matrix_rank(A) < len(free):
            raise ValueError("check rigid modes, disconnected nodes and element conditioning")
        u[free] = np.linalg.solve(A, f.ravel()[free])
    reaction = K @ u - f.ravel()
    stresses = [D @ (B @ u[dofs]-strain) for dofs,B,D,strain,V in records]
    return dict(frame=frame, displacement_m=u.reshape(n,3).tolist(),
                deformed_m=(x+u.reshape(n,3)).tolist(), stress_Pa=np.array(stresses).tolist(),
                volume_m3=[r[-1] for r in records], reaction_N=reaction.reshape(n,3).tolist(),
                residual_N=float(np.max(abs(reaction[free]), initial=0)))
