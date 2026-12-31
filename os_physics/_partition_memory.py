"""Transfer P1 velocity and P0 stress-free strain and material variables."""
import numpy as np

from . import cad_reshape, _sparse
from .field_store import _box_index
from ._remap import _cells
from .overlap import _array


def _read(row, mesh):
    memory = row["memory"]
    if set(memory) != {"velocity_m_s","eigenstrain","internal"}:
        raise ValueError("supply velocity_m_s, eigenstrain and named internal fields")
    shape = () if mesh is None else (len(mesh["cells"]),)
    nodes = () if mesh is None else (len(mesh["nodes"]),)
    labels = sorted(memory["internal"])
    if not all(isinstance(k,str) and k.strip() for k in labels):
        raise ValueError("name each internal variable including its unit")
    values = [_array(memory["eigenstrain"], (*shape,6), "eigenstrain")]
    for k in labels:
        values.append(_array(memory["internal"][k], shape, k)[...,None])
    return (_array(memory["velocity_m_s"], (*nodes,3), "velocity_m_s"),
            np.concatenate(values,axis=-1),labels)


def transfer(old, new, previous, added, key):
    if key in old:
        velocity, values, labels = _read(previous[key],old[key])
    if key not in new:
        return
    v0, fill, names = _read(added[key],None)
    dst, right, size = _cells(new[key])
    if key not in old:
        result = np.tile(fill,(len(size),1))
        speed = np.tile(v0,(len(new[key]["nodes"]),1))
    else:
        if names != labels:
            raise ValueError("match internal variables across each material edit")
        src, left, _ = _cells(old[key])
        candidates = _box_index(left.min(axis=1),left.max(axis=1))
        # Integrate differences from a uniform fill, using the same intersections
        # as the thermal edit. The old and new bases each sum to one.
        result = np.tile(fill,(len(size),1))
        load = np.zeros((len(new[key]["nodes"]),3))
        skip = set(new[key].get("replace_local",[]))
        for j,tet in enumerate(right):
            if j in skip:
                continue
            for i in candidates(tet.min(axis=0),tet.max(axis=0)):
                W = cad_reshape._weights(left[i],tet)
                if W is not None:
                    result[j] += W.sum()/size[j]*(values[i]-fill)
                    load[dst[j]] += W @ (velocity[src[i]]-v0)
        M = _sparse.matrix(dst,size[:,None,None]*(1+np.eye(4))/20,len(load))
        solve = _sparse.factor(M,"singular velocity projection")
        speed = v0+np.column_stack([solve(col) for col in load.T])
    return dict(velocity_m_s=speed.tolist(),eigenstrain=result[:,:6].tolist(),
                internal={k:result[:,6+i].tolist() for i,k in enumerate(names)})


def inertia(mesh, groups, initial, material, fixed, records):
    cells, _, V = _cells(mesh)
    density = _array([material[m]["rho_kg_m3"] for m in mesh["cell_regions"]], V.shape, "density")
    if min(density) <= 0:
        raise ValueError("positive density required for dynamics")
    blocks = (density*V)[:,None,None]*(1+np.eye(4))/20
    M = _sparse.matrix(cells,blocks,len(mesh["nodes_m"]))
    rhs = np.zeros((M.shape[0],6))
    strain = np.zeros((len(V),6))
    for key,group in groups.items():
        velocity, values, _ = _read(initial[key],group)
        local = np.hstack([_array(initial[key]["displacement_m"],velocity.shape,"displacement"),velocity])
        selection = group["cells"]
        strain[selection] = values[:,:6]
        np.add.at(rhs,cells[selection],blocks[selection] @ local[group["tetrahedra"]])
    # Weld the independently projected traces in the consistent mass metric.
    fields = np.zeros_like(rhs)
    for j in range(3):
        free = np.setdiff1d(np.arange(len(rhs)),[d//3 for d in fixed if d%3==j])
        if len(free):
            solve = _sparse.factor(M[free][:,free],"singular bonded projection")
            for k in (j,j+3):
                fields[free,k] = solve(rhs[free,k])
    preload = np.zeros(M.shape[0]*3)
    for e,(dofs,B,D,_,vol) in zip(strain,records):
        preload[dofs] += vol*B.T @ D @ e
    return M,fields[:,:3],fields[:,3:],strain,preload
