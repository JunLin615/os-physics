"""Nonlinear average acceleration increments from a tagged equilibrium."""
import numpy as np
from scipy.sparse.linalg import spsolve

from . import _sparse
from .import_contact import _step
from .surface_contact import _array, _law


def integrate(x, surfaces, K, M, free, springs, B, area, normal, params, links, extension,
              row, *, times_s, mass_per_s, loads=None, base_m_s2=None, tolerance_N=1e-8,
              max_iterations=30):
    if not isinstance(times_s, list) or len(times_s) < 2:
        raise ValueError("use at least two transient times_s")
    n = len(times_s)
    times = _array(times_s, (n,), "times_s")
    if (times[0] != 0 or np.any(np.diff(times) <= 0) or type(mass_per_s) not in (int, float)
            or not 0 <= mass_per_s < np.inf or type(tolerance_N) not in (int, float)
            or not 0 < tolerance_N < np.inf or type(max_iterations) is not int or max_iterations < 1):
        raise ValueError("check times increasing from zero, damping, tolerance_N and iteration limit")
    if loads is None:
        loads = [[] for _ in times]
    if not isinstance(loads, list) or len(loads) != n or not all(isinstance(v, list) for v in loads):
        raise ValueError("give one list of face loads per transient time")
    base = np.zeros((n, 3)) if base_m_s2 is None else _array(base_m_s2, (n, 3), "base_m_s2")

    reference = np.asarray(row["structure"]["displacement_m"]).ravel()
    anchors = np.asarray(row["anchor_m"])
    initial = np.asarray(row["force_N"]).ravel()
    ids = np.arange(B.shape[0]).reshape(-1, 3)
    links.set_shortening(extension)
    u = np.zeros(x.size)
    v = np.zeros_like(u)
    tension0 = links.force(u)
    previous = np.asarray(row["state"])
    taut = tension0 > 0
    samples = []

    for i, t in enumerate(times):
        applied = np.asarray(_step(x, {}, surfaces, loads=loads[i])["loads_N"])
        drive = applied.ravel()-M @ np.tile(base[i], len(x))
        if i == 0:
            a = np.zeros_like(u)
            a[free] = spsolve(M[free][:, free], drive[free])
            residual = M @ a-drive
            iteration = 0
            pressure, shear, state, gap = map(np.asarray, (
                row["pressure_Pa"], row["shear_Pa"], row["state"], row["effective_gap_m"]))
            force = initial
        else:
            dt = t-times[i-1]
            predictor = u+dt*v+.25*dt**2*a
            mid = v+.5*dt*a

            def evaluate(q):
                accel = (4/dt**2)*(q-predictor)
                velocity = mid+.5*dt*accel
                # Keep the old anchor through all Newton iterations. Only
                # the accepted endpoint commits the Coulomb return.
                law = _law((B @ (reference+q)).reshape(-1, 3), anchors, normal, params)
                nodal = (area[:, None]*(law[0][:, None]*normal+law[1])).ravel()
                r = (M @ (accel+mass_per_s*velocity) + K @ q - drive
                     - B.T @ (nodal-initial) + links.B.T @ (links.force(q)-tension0))
                return np.max(abs(r[free])), r, law, nodal, accel, velocity

            failure = f"transient contact unresolved at index {i}, refine times_s"
            u = predictor.copy()
            for iteration in range(max_iterations+1):
                error, residual, law, force, a, v = evaluate(u)
                if error <= tolerance_N:
                    break
                if iteration == max_iterations:
                    raise RuntimeError(failure)
                D = _sparse.matrix(ids, area[:, None, None]*law[2], B.shape[0])
                J = K + (4/dt**2+2*mass_per_s/dt)*M + B.T @ D @ B
                if len(extension):
                    J += links.tangent(u)
                change = spsolve(J[free][:, free], -residual[free])
                for cut in range(20):
                    trial = u.copy()
                    trial[free] += (0.5**cut)*change
                    if evaluate(trial)[0] < error:
                        u = trial
                        break
                else:
                    raise RuntimeError(failure)
            pressure, shear, _, state, anchors, gap = law

        error = float(np.max(abs(residual[free])))
        residual[free] = 0.
        tension = links.force(u)
        foundation = -(springs @ u) if springs is not None else np.zeros_like(u)
        samples.append(dict(
            time_s=float(t), iterations=iteration, max_free_residual_N=error,
            relative_m=u.reshape(-1, 3).tolist(), relative_velocity_m_s=v.reshape(-1, 3).tolist(),
            absolute_accel_m_s2=(a.reshape(-1, 3)+base[i]).tolist(),
            loads_N=applied.tolist(), reaction_N=residual.reshape(-1, 3).tolist(),
            foundation_N=foundation.reshape(-1, 3).tolist(),
            drag_N=(-mass_per_s*(M @ v)).reshape(-1, 3).tolist(),
            pressure_Pa=pressure.tolist(), shear_Pa=shear.tolist(), state=state.tolist(),
            contact_force_N=force.reshape(-1, 3).tolist(), effective_gap_m=gap.tolist(),
            tie_extension_m=(links.B @ u+links.shortening).tolist(),
            tie_tension_N=tension.tolist(), changed_samples=np.flatnonzero(state != previous).tolist(),
            changed_ties=np.flatnonzero((tension > 0) != taut).tolist()))
        previous, taut = state, tension > 0
    return samples
