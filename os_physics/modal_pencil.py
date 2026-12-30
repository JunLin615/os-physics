"""Rational bounds for a complete candidate basis of a symmetric definite pencil."""
from fractions import Fraction as Q
from math import lcm

import numpy as np

from .modal_gate_box import _exact


def _integers(matrix, n):
    matrix = np.asarray(matrix, dtype=object)
    if matrix.shape != (n, n):
        raise ValueError("expected square matrices and a complete candidate basis")
    values = [_exact(x) for x in matrix.flat]
    scale = lcm(*(x.denominator for x in values))
    return np.array([x.numerator*(scale//x.denominator) for x in values],
                    dtype=object).reshape(matrix.shape), scale


def _defect(matrix, basis, divisor, diagonal):
    # The infinity norm bounds the spectral norm of each symmetric defect.
    a, d = _integers(matrix, len(basis))
    if not np.array_equal(a, a.T):
        raise ValueError("provide a symmetric matrix")
    gram = basis.T @ (a @ basis)
    scale = d*divisor**2
    bound = max(Q(sum(abs(row))-abs(row[i]), scale)+abs(Q(row[i], scale)-diagonal[i])
                for i, row in enumerate(gram))
    return gram, scale, bound


def certify(mass, stiffness, square, modes, count):
    """Bound squared-frequency and subspace errors at a mode cut.

    Pass symmetric reference M,K, ascending squared angular frequencies
    D (s^-2), a full matrix V of mass-normalized candidate columns, and
    the number of retained columns. Fractions and floats are taken exactly.
    Projectors are compared in coordinates of V (V.T M V)^(-1/2).
    Set count=0 for the whole spectrum without a cut gap.
    Raises ArithmeticError if positivity or separation is unresolved.
    """
    return _certificate(mass, stiffness, list(map(_exact, square)), modes, count)[0]


def _certificate(mass, stiffness, square, modes, count):
    n = len(square)
    if type(count) is not int or not 0 <= count < n:
        raise ValueError("count must be nonnegative and leave modes to bound")
    if square[0] <= 0 or square != sorted(square):
        raise ValueError("require ordered positive squared frequencies")
    basis, scale = _integers(modes, n)
    gram, mg, g = _defect(mass, basis, scale, [1]*n)
    if g >= 1:
        raise ArithmeticError("mass normalization unresolved")
    energy, kh, h = _defect(stiffness, basis, scale, square)
    # R=(V.T M V)^(-1/2), ||R-I|| <= (1-g)^(-1/2)-1.
    # Bound R H R - D by R(H-D)R + (R-I)D R + D(R-I).
    error = (h+square[-1]*g)/(1-g)
    if square[0] <= error:
        raise ArithmeticError("positive spectrum unresolved")
    bounds = dict(mass_defect=g, stiffness_defect_s2=h, square_error_s2=error,
                  normalization_error=g/(1-g))
    matrices = (gram, mg), (energy, kh)
    return _cut(bounds, square, count, *matrices), *matrices


def _off_block(matrix, count):
    """Upper bound on the spectral norm of the high by low block."""
    a, scale = matrix
    block = abs(a[count:, :count])
    return _root(Q(max(block.sum(axis=0))*max(block.sum(axis=1)), scale**2))


def _block_edge(gram, energy, block, upper):
    """Rayleigh quotient bound on one principal block, in s^-2."""
    g, mg = gram
    h, kh = energy
    sign = 1 if upper else -1
    ratios = []
    for i, (grow, hrow) in enumerate(zip(g[block, block], h[block, block], strict=True)):
        # Bound each cross term by |a_ij| (x_i²+x_j²). Both lower
        # diagonals are positive by the global defect checks.
        num = hrow[i]+sign*(sum(abs(hrow))-hrow[i])
        den = grow[i]-sign*(sum(abs(grow))-grow[i])
        ratios.append(Q(num*mg, den*kh))
    return (max if upper else min)(ratios)


def _cut(bounds, square, count, gram, energy):
    if not count:
        return dict(bounds, cut_gap_lower_s2=None, projector_error=Q())
    error = bounds["square_error_s2"]
    low = square[count-1]+error
    high = square[count]-error
    # Min-max uses each trial space separately. No orthogonality
    # between the low and high coordinate blocks in G is required.
    low = min(low, _block_edge(gram, energy, slice(count), True))
    high = max(high, _block_edge(gram, energy, slice(count, None), False))
    gap = high-low
    if gap <= 0 or square[count] == square[count-1]:
        raise ArithmeticError("cut separation unresolved")
    angle = Q(1)
    if high > square[count-1]:
        angle = min(angle, error/(high-square[count-1]))
    # Test the low block against the actual high invariant subspace.
    # Its normalized Ritz residual sees only cross-block entries.
    lower = 1-bounds["mass_defect"]
    coupling = _off_block(gram, count)
    edge = (square[count-1]+bounds["stiffness_defect_s2"])/lower
    residual = (_off_block(energy, count)+coupling*edge)/lower
    # The low block belongs to the original nonorthogonal basis.
    # Transforming it by sqrt(G) contributes its own subspace angle.
    angle = min(angle, residual/gap+coupling/(2*lower))
    return dict(bounds, cut_gap_lower_s2=gap,
                projector_error=angle)


def _root(q):
    from math import isqrt

    if not q:
        return Q()
    a, b = isqrt(q.numerator), isqrt(q.denominator)
    if a*a == q.numerator and b*b == q.denominator:
        return Q(a, b)
    return Q(isqrt(q*2**320 // 1)+1, 2**160)


def _norm(row):
    return _root(sum((x*x for x in row), Q()))


def tail_error(mass, stiffness, square, modes, count, times, loads, readout,
               force, projection, decay, *, mass_per_s, stiffness_s):
    """Bound absolute readout error between exact and frozen omitted modes.

    Reference loads (N) have one row per knot, one column per free DOF.
    The reference readout acts on DOFs in metres. Use piecewise linear
    loads, rest initial state, and reference Rayleigh damping. The three
    frozen arrays force, projection and decay contain omitted modes only,
    as for modal_gate_box.averages. The bound applies throughout the drive
    and after a common passive first-order filter and normalized exposure.
    For count=0 supply all modes to bound the full forced response.
    Matrices of readout and projection rows return one report per row.
    """
    square = list(map(_exact, square))
    bounds, gram, energy = _certificate(mass, stiffness, square, modes, count)
    inputs = _prepare(modes, times, loads, readout, force, projection, decay,
                      len(square), len(square)-count, mass_per_s, stiffness_s)
    times, load, reads, f, projections, d, alpha, beta, single = inputs
    reports = _estimate(bounds, square, count, times, load, reads, f, projections, d, alpha, beta)
    if not count:
        _direct(reports, gram, energy, times, square, load, reads, f, projections, d, alpha, beta)
    return reports[0] if single else reports


def _project(rows, basis, divisor):
    """Exact row projection using the same scaled basis as the pencil."""
    projected = []
    for row in rows:
        scale = lcm(*(x.denominator for x in row))
        numerators = np.array([x.numerator*(scale//x.denominator) for x in row], object)
        denominator = scale*divisor
        projected.append([Q(x, denominator) for x in numerators @ basis])
    return np.array(projected, object)


def _prepare(modes, times, loads, readout, force, projection, decay, n, h, mass_per_s, stiffness_s):
    times = list(map(_exact, times))
    if len(times) < 2 or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("increasing drive times required")

    def array(data, shape):
        a = np.asarray(data, object)
        if a.shape != shape:
            raise ValueError("check free DOFs, omitted mode count and knot count")
        return np.vectorize(_exact, otypes=[object])(a)

    basis, divisor = _integers(modes, n)
    load = _project(array(loads, (len(times), n)), basis, divisor)
    single = np.ndim(readout) == 1
    if single:
        readout, projection = [readout], [projection]
    if np.ndim(readout) != 2 or not len(readout):
        raise ValueError("give a vector or rows of readout coefficients")
    reads = _project(array(readout, (len(readout), n)), basis, divisor)
    f = array(force, (len(times), h))
    projections = array(projection, (len(readout), h))
    d = array(decay, (h,))
    alpha, beta = _exact(mass_per_s), _exact(stiffness_s)
    if min(alpha, beta, min(d)) < 0:
        raise ValueError("nonnegative damping required")
    return times, load, reads, f, projections, d, alpha, beta, single


def _estimate(bounds, square, count, times, load, reads, f, projections, d, alpha, beta):
    eps = bounds["square_error_s2"]
    angle = bounds["projector_error"]
    normalization = bounds["normalization_error"]
    # Exact high projector P acts on the normalized drive. The reference
    # coordinate load below the nominal cut leaks by at most the angle.
    load_error = max(normalization*_norm(row)+angle*_norm(row[:count])
                     + _norm(row[count:]-frozen)
                     for row, frozen in zip(load, f, strict=True))
    damping_error = max(abs(a-alpha-beta*b) for a, b in zip(d, square[count:], strict=True))

    # Frozen displacement and velocity by superposition of step responses.
    variation = _norm(f[0])+sum(_norm(delta) for delta in np.diff(f, axis=0))
    q = 2*variation/square[count]
    velocity = variation*_root(1/square[count])
    # Energy estimate for the reference high response minus P q_frozen.
    residual = load_error+eps*(q+beta*velocity)+damping_error*velocity
    projected = (times[-1]-times[0])*residual*_root(1/(square[count]-eps))
    reports = []
    for read, p in zip(reads, projections, strict=True):
        read_error = normalization*_norm(read)+_norm(read[count:]-p)
        error = (1+normalization)*_norm(read)*(projected+angle*q)+read_error*q
        reports.append(dict(**bounds, load_error=load_error, read_error=read_error,
                            damping_error_per_s=damping_error, projected_error=projected,
                            readout_error_m=error))
    return reports


def _direct(reports, gram, energy, times, square, load, reads, f, projections, d, alpha, beta):
    """Bound the residual of V q in physical coordinates, without whitening V."""
    g = reports[0]["mass_defect"]
    h = reports[0]["stiffness_defect_s2"]
    mass = gram[0]*Q(1, gram[1])
    stiffness = energy[0]*Q(1, energy[1])
    square = np.asarray(square, object)
    # Retain the cancellation between assembly errors and eigenpair
    # defects, including the actual supplied modal decay coefficients.
    defect = stiffness-mass*square
    drag = alpha*mass+beta*stiffness-mass*d
    drive = max(_norm(row) for row in load-f @ mass)
    variation = abs(f[0])+abs(np.diff(f, axis=0)).sum(axis=0)
    # Round positive displacement bounds outward to avoid a common
    # denominator growing as the product of all modal frequencies.
    scale = 2**160
    motion = np.array([Q(-(-2*v*scale//k), scale)
                       for v, k in zip(variation, square, strict=True)], object)
    speed = variation*np.array([_root(1/k) for k in square], object)
    residual = drive+_norm(abs(defect) @ motion+abs(drag) @ speed)
    energy_bound = (times[-1]-times[0])*residual*_root(1/(1-g))
    for report, read, p in zip(reports, reads, projections, strict=True):
        # H >= D-hI and h < min(D) by the spectrum check. Bound the
        # inverse diagonal factors separately to control denominator size.
        compliance = _norm([r*_root(1/(k-h)) for r, k in zip(read, square, strict=True)])
        direct = compliance*energy_bound+abs(read-p) @ motion
        original = report["readout_error_m"]
        report.update(normalized_error_m=original, direct_error_m=direct,
                      readout_error_m=min(original, direct))
