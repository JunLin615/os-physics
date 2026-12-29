"""Steady and transient absorbed power to thermoelastic displacement on one conforming mesh."""
import numpy as np
from . import solid, transfer, _sparse
from scipy.sparse import diags


def _conduction(x, cells, material_ids, k, times_s=None, capacity_J_m3K=None):
    n = len(x)
    # Validate connectivity before indexing the thermal operator.
    if (cells.shape != (len(cells),4) or cells.dtype.kind not in "iu" or cells.min()<0
            or cells.max()>=n or len(material_ids) != len(cells)):
        raise ValueError("check tetrahedral connectivity and material_ids")
    blocks = []
    cap = np.zeros(n)
    if times_s is not None:
        cv = np.asarray(capacity_J_m3K, float)
        if cv.shape != k.shape or not np.isfinite(cv).all() or np.any(cv <= 0):
            raise ValueError("capacity_J_m3K requires positive volumetric capacity per material")
    operators = []
    for ids, mid in zip(cells, material_ids):
        if type(mid) is not int or not 0 <= mid < len(k):
            raise ValueError("invalid material index")
        edges = x[ids[1:]] - x[ids[0]]
        if np.linalg.matrix_rank(edges) != 3:
            raise ValueError("degenerate tetrahedron")
        grad = np.linalg.inv(edges).T
        grad = np.vstack((-grad.sum(axis=0), grad))
        volume = abs(np.linalg.det(edges))/6
        blocks.append(k[mid]*volume * (grad @ grad.T))
        if times_s is not None:
            cap[ids] += cv[mid]*volume/4
        operators.append(-k[mid]*grad.T)
    H = _sparse.matrix(cells, blocks, n)
    return H, operators, cap


def _boundary(n, fixed_K):
    T = np.zeros(n)
    for i, value in fixed_K.items():
        if isinstance(i,str) and i.isdecimal():
            i = int(i)
        if type(i) is not int or not 0 <= i < n or value <= 0 or T[i]:
            raise ValueError("fixed_K requires unique nodes and positive kelvin")
        T[i] = value
    free = T == 0
    return T, free


def solve(structure, absorption, triangles, conductivity_W_mK, fixed_K,
          reference_K, observe, tolerance_m=1e-9, times_s=None, initial_K=None,
          capacity_J_m3K=None, power_scale=None, pose_indices=None):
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
    H, operators, cap = _conduction(x, cells, structure["material_ids"], k, times_s, capacity_J_m3K)
    T, free = _boundary(n, fixed_K)
    A = H[free][:,free]
    q = np.asarray(projection["nodal_power_W"])
    obs = np.asarray(observe)
    if obs.ndim != 1 or obs.dtype.kind not in "iu" or len(np.unique(obs)) != len(obs) or (
            len(obs)<3 or obs.min()<0 or obs.max()>=n):
        raise ValueError("observe requires three or more unique node indices")

    def mechanical(temp):
        fields = solid.solve(**structure, delta_K=temp-reference_K)
        pose = transfer.solve(operation="pose", frame=structure["frame"], source="computed solid",
                              points_m=x[obs], displacement_m=np.array(fields["displacement_m"])[obs])
        return fields, pose

    history = {}
    if times_s is None:
        if any(v is not None for v in (capacity_J_m3K, power_scale, initial_K, pose_indices)):
            raise ValueError("provide times_s for transient assembly inputs")
        if free.any():
            direct = _sparse.factor(A, "provide a thermal reference for each connected body")
            T[free] = direct((q - H @ T)[free])
        sink = q - H @ T
        balance = sink[~free].sum()-projection["total_W"]
    else:
        times = np.asarray(times_s, float)
        if (times.ndim != 1 or len(times)<2 or not np.isfinite(times).all()
                or times[0] != 0 or np.any(np.diff(times) <= 0)):
            raise ValueError("times_s must start at zero and strictly increase")
        scale = np.ones(len(times)-1) if power_scale is None else np.asarray(power_scale, float)
        if scale.shape != (len(times)-1,) or not np.isfinite(scale).all() or np.any(scale < 0):
            raise ValueError("power_scale needs one nonnegative multiplier per interval")
        initial = np.asarray(initial_K, float)
        if (initial.shape != (n,) or not np.isfinite(initial).all() or np.any(initial<=0)
                or np.any(initial[~free] != T[~free])):
            raise ValueError("initial_K must be positive per node and match fixed_K")
        if np.any(cap <= 0):
            raise ValueError("every transient node needs positive assembled thermal capacity")
        indices = [] if pose_indices is None else list(pose_indices)
        if (any(type(i) is not int or not 0 <= i < len(times) for i in indices)
                or len(set(indices)) != len(indices)):
            raise ValueError("pose_indices must contain unique time indices")
        T[:] = initial
        temperatures = [T.tolist()]
        audit = []
        last_dt = None
        for dt, factor in zip(np.diff(times), scale):
            # Solve increments to avoid subtracting large absolute storage terms.
            previous = T.copy()
            applied = factor*q
            if free.any():
                if last_dt != dt:
                    direct = _sparse.factor(A + diags(cap[free]/dt), "check capacity and step scaling")
                    last_dt = dt
                T[free] += direct((applied - H @ previous)[free])
            if not np.isfinite(T).all() or np.any(T <= 0):
                raise ValueError("nonphysical temperature, inspect grid and time steps")
            change = cap*(T-previous)
            sink = applied - H @ T - change/dt
            supplied = factor*projection["total_W"]
            balance = sink[~free].sum() + change.sum()/dt - supplied
            audit.append(dict(input_J=float(dt*supplied), stored_J=float(change.sum()),
                              sink_J=float(dt*sink[~free].sum()), imbalance_J=float(-balance*dt),
                              residual_W=float(max(abs(sink[free]), default=0))))
            temperatures.append(T.tolist())
        history = dict(times_s=times.tolist(), history_K=temperatures, intervals=audit,
                       capacity_J_K=cap.tolist(), power_scale=scale.tolist())
    if not np.isfinite(T).all() or np.any(T <= 0):
        raise ValueError("nonphysical solution, inspect mesh and temperature limits")
    flux = [op @ T[cell] for op, cell in zip(operators,cells)]
    fields, pose = mechanical(T)
    if history:
        history["pose_history"] = [
            dict(index=i, time_s=float(times[i]),
                 pose=pose if i == len(times)-1 else mechanical(np.asarray(temperatures[i]))[1])
            for i in indices]
    return dict(projection=projection, temperature_K=T.tolist(), flux_W_m2=np.array(flux).tolist(),
                sink_W=np.where(free,0,sink).tolist(), residual_W=float(max(abs(sink[free]),default=0)),
                balance_W=float(balance), structure=fields, pose=pose, **history)
