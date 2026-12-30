"""Two-step transient cross-check using full matrices and extrapolated heating."""
import numpy as np
from scipy.linalg import cho_factor, cho_solve


def advance(initial, H, C, heat, duration, count, *, scales=(1., 1.), observe=None):
    """BDF2 conduction with extrapolated optical loads and a trapezoidal start."""
    if type(count) is not int or count < 1 or not 0 < duration < np.inf:
        raise ValueError("positive duration and count required")
    if len(scales) != 2 or not all(0 <= s < np.inf for s in scales):
        raise ValueError("two finite nonnegative power scales required")
    h = duration/count
    factors = np.linspace(*scales, count+1)
    first = factors[0]*heat(initial)
    predict = cho_solve(cho_factor(C+h*H), C @ initial+h*first)
    source = h/2*(first+factors[1]*heat(predict))
    current = cho_solve(cho_factor(C+h/2*H), (C-h/2*H) @ initial+source)
    loss = h/2*(H @ (current+initial))
    supplied, rejected = source.copy(), loss.copy()
    defect = float(abs(C @ (current-initial)-source+loss).max())
    if observe is not None:
        observe(1, current.copy())
    minimum = 0.
    previous = initial
    factor = cho_factor(3*C+2*h*H)
    for i in range(1, count):
        second = factors[i]*heat(current)
        load = 2*second-first
        minimum = min(minimum, float(load.min()))
        updated = cho_solve(factor, C @ (4*current-previous)+2*h*load)
        # 3*increment - previous_increment = 2*h*(load - conduction).
        source = (2*h*load+source)/3
        loss = (2*h*(H @ updated)+loss)/3
        defect = max(defect, float(abs(C @ (updated-current)-source+loss).max()))
        supplied += source
        rejected += loss
        first, previous, current = second, current, updated
        if observe is not None:
            observe(i+1, current.copy())
    stored = C @ (current-initial)
    return current, dict(negative_extrapolation_W=minimum,
                         input_J=float(supplied.sum()), conduction_J=float(rejected.sum()),
                         storage_J=float(stored.sum()), max_step_defect_J=defect,
                         max_nodal_defect_J=float(abs(supplied-rejected-stored).max()))
