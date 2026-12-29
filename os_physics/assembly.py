"""Steady absorbed power to thermoelastic displacement on one conforming mesh."""
import numpy as np
from . import solid, transfer


def solve(structure, absorption, triangles, conductivity_W_mK, fixed_K,
          reference_K, observe, tolerance_m=1e-9):
    """Isotropic per-material conduction with prescribed nodal temperatures."""
    x = np.asarray(structure["nodes_m"], float)
    n = len(x)
    cells = np.asarray(structure["tetrahedra"])
    k = np.asarray(conductivity_W_mK, float)
    if k.shape != (len(structure["materials"]),) or np.any(k <= 0) or reference_K <= 0:
        raise ValueError("need positive reference_K and conductivity per material")
    if "delta_K" in structure:
        raise ValueError("assembly derives delta_K from absorbed power")
    projection = transfer.solve(operation="power", **absorption, mesh_frame=structure["frame"],
                                nodes_m=x, triangles=triangles, tolerance_m=tolerance_m)
    if projection["uncovered_indices"]:
        raise ValueError(f"uncovered power samples {projection['uncovered_indices']}, check transfer")
    for face in triangles:
        if np.count_nonzero(np.isin(cells, face).sum(axis=1)==3) != 1:
            raise ValueError("absorption requires exterior triangles")
    # Validate connectivity before indexing the thermal operator.
    if (cells.shape != (len(cells),4) or cells.dtype.kind not in "iu" or cells.min()<0
            or cells.max()>=n or len(structure["material_ids"]) != len(cells)):
        raise ValueError("check tetrahedral connectivity and material_ids")
    H = np.zeros((n,n))
    operators = []
    for ids, mid in zip(cells, structure["material_ids"]):
        if type(mid) is not int or not 0 <= mid < len(k):
            raise ValueError("invalid material index")
        edges = x[ids[1:]] - x[ids[0]]
        if np.linalg.matrix_rank(edges) != 3:
            raise ValueError("degenerate tetrahedron")
        grad = np.linalg.inv(edges).T
        grad = np.vstack((-grad.sum(axis=0), grad))
        H[np.ix_(ids,ids)] += k[mid]*abs(np.linalg.det(edges))/6 * (grad @ grad.T)
        operators.append(-k[mid]*grad.T)
    T = np.zeros(n)
    for i, value in fixed_K.items():
        if isinstance(i,str) and i.isdecimal():
            i = int(i)
        if type(i) is not int or not 0 <= i < n or value <= 0 or T[i]:
            raise ValueError("fixed_K requires unique nodes and positive kelvin")
        T[i] = value
    free = T == 0
    A = H[free][:,free]
    q = projection["nodal_power_W"]
    if free.any():
        if np.linalg.matrix_rank(A) != len(A):
            raise ValueError("provide a thermal reference for each connected body")
        T[free] = np.linalg.solve(A, (q - H @ T)[free])
    if np.any(T <= 0):
        raise ValueError("nonphysical solution, inspect mesh and temperature limits")
    sink = q - H @ T
    flux = [op @ T[cell] for op, cell in zip(operators,cells)]
    fields = solid.solve(**structure, delta_K=T-reference_K)
    obs = np.asarray(observe)
    if obs.ndim != 1 or obs.dtype.kind not in "iu" or len(np.unique(obs)) != len(obs) or (
            len(obs)<3 or obs.min()<0 or obs.max()>=n):
        raise ValueError("observe requires three or more unique node indices")
    pose = transfer.solve(operation="pose", frame=structure["frame"], source="computed solid",
                          points_m=x[obs], displacement_m=np.array(fields["displacement_m"])[obs])
    return dict(projection=projection, temperature_K=T.tolist(), flux_W_m2=np.array(flux).tolist(),
                sink_W=np.where(free,0,sink).tolist(), residual_W=float(max(abs(sink[free]),default=0)),
                balance_W=float(sink[~free].sum()-projection["total_W"]), structure=fields, pose=pose)
