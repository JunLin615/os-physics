"""Implicit feedback using the full thermal step map and recent load residuals."""
import numpy as np
from scipy.linalg import cho_factor, cho_solve


def close(load, matrix, rhs, weight, heat, power, step, limit=20):
    """Anderson mixing on nodal heat, with direct residual checks."""
    values, errors = [], []
    for k in range(limit):
        trial = cho_solve(matrix, rhs+weight*load)
        updated = power*heat(trial)
        change = updated-load
        error = float(abs(change).max())
        increment = float(abs(cho_solve(matrix, weight*change)).max())
        if error <= 1e-11 and increment <= 1e-10:
            return trial, updated, dict(calls=k+1, error_W=error, correction_K=increment)
        if errors:
            differences = np.column_stack([x-change for x in errors])
            coefficients = np.linalg.lstsq(differences, -change, rcond=1e-12)[0]
            load = updated+np.column_stack([q-updated for q in values]) @ coefficients
        else:
            load = updated
        values = (values+[updated])[-5:]
        errors = (errors+[change])[-5:]
    raise RuntimeError(f"implicit feedback unresolved at step {step} after {limit} calls")


def advance(initial, H, C, heat, duration, count, *, scales=(1., 1.), observe=None):
    """Solve the trapezoidal start and every BDF2 step with re-evaluated heat."""
    if type(count) is not int or count < 1 or not 0 < duration < np.inf:
        raise ValueError("positive duration and count required")
    if len(scales) != 2 or not all(0 <= s < np.inf for s in scales):
        raise ValueError("two finite nonnegative power scales required")
    h = duration/count
    factors = np.linspace(*scales, count+1)
    first = factors[0]*heat(initial)
    rhs = (C-h/2*H) @ initial+h/2*first
    current, second, report = close(first, cho_factor(C+h/2*H), rhs, h/2, heat, factors[1], 1)
    audit = [report]
    source, loss = h/2*(first+second), h/2*(H @ (current+initial))
    supplied, rejected = source.copy(), loss.copy()
    defect = float(abs(C @ (current-initial)-source+loss).max())
    if observe is not None:
        observe(1, current.copy())
    previous = initial
    factor = cho_factor(3*C+2*h*H)
    for i in range(1, count):
        updated, load, report = close(2*second-first, factor, C @ (4*current-previous),
                                      2*h, heat, factors[i+1], i+1)
        audit.append(report)
        source = (2*h*load+source)/3
        loss = (2*h*(H @ updated)+loss)/3
        defect = max(defect, float(abs(C @ (updated-current)-source+loss).max()))
        supplied += source
        rejected += loss
        first, second, previous, current = second, load, current, updated
        if observe is not None:
            observe(i+1, current.copy())
    stored = C @ (current-initial)
    return current, dict(feedback=audit, input_J=float(supplied.sum()),
                         conduction_J=float(rejected.sum()), storage_J=float(stored.sum()),
                         max_step_defect_J=defect,
                         max_nodal_defect_J=float(abs(supplied-rejected-stored).max()))
