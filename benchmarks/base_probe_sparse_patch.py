"""Compare fine Q2 patch windows using sparse modes and residual static compliances."""
import argparse
import json

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu

from os_physics.base_response import _check_count
from os_physics.sensor_log import acceleration_drive
from .base_factor import _mean
from .base_matrix import _line
from .base_probe_mesh import case
from .base_probe_ritz_clock import histories, ticks, allowances
from .base_sync import _propagate


def product(x, y, z):
    return sparse.kron(x, sparse.kron(y, z, format="csr"), format="csr")


def assemble(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive mesh count required")
    lines = [_line(k, .1/n) for k in (2*n, n, n)]
    load = np.array([1.])
    for d, line in enumerate(lines):
        skip = int(d == 0)
        load = np.kron(load, line[0].sum(axis=1)[skip:])
        lines[d] = [sparse.csr_matrix(a[skip:, skip:], dtype=float) for a in line]

    def grad(i, j):
        return product(*(g[1] if i == j == d else g[2] if i == d else
                         g[2].T if j == d else g[0] for d, g in enumerate(lines)))

    laplace = sum(grad(i, i) for i in range(3))
    k = sparse.bmat([[grad(i, j)+grad(j, i)+(laplace if i == j else 0.)
                      for j in range(3)] for i in range(3)], format="csc")
    mass = sparse.kron(sparse.eye(3), grad(None, None), format="csc")
    read = np.zeros((3, 4*n, 2*n+1, 2*n+1))
    read[2, -1] = np.outer(_mean(n, .07, .09), _mean(n, .05, .07))
    return 1200*mass, 480000*k, 1200*np.kron(np.eye(3), load.astype(float)[:, None]), read.ravel()


def window_bounds(windows, starts, amplitudes, first_omitted, alpha, beta):
    """Causal remainder bound after a positive lag and rectangular exposure."""
    # For a homogeneous modal term h, integrate lambda*h = -(h'+c*h)'.
    # The energy norm bounds |h'+c*h| by sqrt(lambda+c^2)*amplitude.
    # A positive lag mixes earlier intervals, never increasing their
    # maximum overlap with a response that starts at a known knot.
    width = np.diff(windows)
    overlap = np.clip(windows[..., 1:]-starts, 0., width)
    scale = np.sqrt(1/first_omitted+(alpha/first_omitted+beta)**2)
    return (np.minimum(overlap, 2*scale)/width) @ amplitudes


def inertia(K, M, shift):
    """Negative pivots of a symmetrically permuted shifted stiffness."""
    scale = sparse.diags(1/np.sqrt(K.diagonal()))
    pencil = (scale @ (K-shift*M) @ scale).tocsc()
    factor = splu(pencil, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.,
                  options={"SymmetricMode": True, "Equil": False})
    pivots = factor.U.diagonal()
    if (not np.array_equal(factor.perm_r, factor.perm_c) or not np.isfinite(pivots).all()
            or abs(pivots).min() <= len(pivots)*np.finfo(float).eps):
        raise ArithmeticError("shifted inertia unresolved")
    return dict(below=int((pivots < 0.).sum()), smallest_abs_pivot=float(abs(pivots).min()),
                largest_abs_pivot=float(abs(pivots).max()), shift_Hz=float(np.sqrt(shift)/(2*np.pi)))


def audit(K, M, square, modes, solve_mass):
    shift = (square[-1]+square[-2])/2
    report = inertia(K, M, shift)
    if report["below"] != len(square)-1:
        raise ArithmeticError(f"shift count mismatch: {report['below']} below cut")
    weighted = M @ modes
    gram = modes.T @ weighted
    residual = K @ modes-weighted*square
    dual = np.sqrt(np.sum(residual*solve_mass(residual), axis=0)/gram.diagonal())
    return dict(report, mass_gram_max=float(abs(gram-np.eye(len(square))).max()),
                max_relative_residual=float(max(dual/square)),
                nearest_lower_gap_ratio=float(dual[-2]/(shift-square[-2])),
                nearest_upper_gap_ratio=float(dual[-1]/(square[-1]-shift)))


def study(n, count=9, offsets=(0., .01531, .06162), *, check_cut=False, per_ms=None, defect=False,
          time_check=None, endpoint=0.):
    data = case([2, 1, 1], "")
    probe = data["relative_probes"]["side"]
    drive = acceleration_drive(data["times_s"], data["acceleration_logs"], 3)
    times = np.array(drive["times_s"])
    tau = probe["readout"]["tau_s"]
    if per_ms is not None:
        if type(per_ms) is not int or per_ms <= 0:
            raise ValueError("positive integer ticks per millisecond required")
        dt = .001/per_ms
        ends = ticks(probe["windows_s"], dt)
        delays = np.arange(-ends.min(), ticks(times, dt)[-1]-ends.max()+1)
        offsets = dt*delays
    windows = np.asarray(probe["windows_s"])[None]+np.asarray(offsets)[:, None, None]
    if endpoint:
        if per_ms is not None:
            raise ValueError("shifted endpoints need direct propagation")
        windows += np.array([-endpoint, endpoint])
        if np.any(np.diff(windows) <= 0):
            raise ValueError("collapsed exposure")
    if per_ms is not None:
        windows = np.clip(windows, times[0], times[-1])  # rounded grid endpoints
    if not np.all((windows >= times[0]) & (windows <= times[-1])):
        raise ValueError("delay exceeds drive record")
    M, K, load, read = assemble(n)
    if type(count) is not int or not 0 < count < len(read)-1:
        raise ValueError("need at least two omitted modes")
    lu = splu(K)
    inverse = sparse.linalg.LinearOperator(K.shape, matvec=lu.solve, dtype=float)
    square, modes = eigsh(K, k=count+1, M=M, sigma=0., OPinv=inverse,
                          v0=np.random.default_rng(42).normal(size=len(read)))
    _check_count(count, square)
    mass_lu = splu(M)
    report = audit(K, M, square, modes, mass_lu.solve) if check_cut else None
    omitted = square[count]
    modes, square = modes[:, :count], square[:count]
    if square[0] <= 0:
        raise ValueError("nonpositive eigenvalue")
    forcing = -load @ np.asarray(drive["support_m_s2"]).T
    force = forcing.T @ modes
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    if per_ms is None:
        area = _propagate(square, read @ modes, force, times, windows.ravel(), decay,
                          tau, False, integrate=True)
    else:
        history = histories(square, read @ modes, force, times, decay, tau, [count], dt)
        area = history[ends+delays[:, None, None], 0]
    means = (np.diff(area.reshape(windows.shape))/np.diff(windows))[:, :, 0]
    # Remove retained components before the static solve to avoid
    # subtracting nearly equal scalar compliances.
    if np.any(forcing[:, 0]):
        raise ValueError("zero initial drive required")
    jumps = np.diff(np.diff(forcing)/np.diff(times), prepend=np.zeros_like(forcing[:, :1]))
    loads = np.column_stack([read, jumps])
    tail = loads-M @ modes @ (modes.T @ loads)
    static = lu.solve(tail)
    inertial = lu.solve(M @ static)
    lagged = data["mass_per_s"]*inertial+data["stiffness_s"]*static
    # For each slope jump J the modal particular response is
    # J*(t-c/lambda)/lambda. Bound the homogeneous initial-data
    # correction with the undriven oscillator energy.
    t = np.maximum(windows[..., None]-times[:-1], 0.)
    step = t+tau*np.expm1(-t/tau)
    ramp = t*t/2-tau*step
    extra = ramp @ (read @ static[:, 1:])-step @ (read @ lagged[:, 1:])
    correction = (np.diff(extra)/np.diff(windows))[:, :, 0]
    # Split the energy weight using an extra inverse stiffness
    # on the readout, so the tail norm discounts high frequencies.
    read_norm = np.sqrt(static[:, 0] @ (M @ static[:, 0]))
    energy2 = np.sum(tail[:, 1:]*static[:, 1:], axis=0)
    # lambda^2 times the squared modal amplitude =
    # J^2*(1/lambda + (c/lambda)^2).
    acceleration = data["mass_per_s"]*static[:, 1:]+data["stiffness_s"]*mass_lu.solve(tail[:, 1:])
    energy2 += np.sum(acceleration*(M @ acceleration), axis=0)
    amplitudes = read_norm*np.sqrt(energy2)
    local = window_bounds(windows, times[:-1], amplitudes, omitted,
                          data["mass_per_s"], data["stiffness_s"])
    extra_fields = {}
    if time_check is not None:
        extra_fields["time_check"] = time_check(
            square, read @ modes, force, times, decay, tau, windows, means, correction,
            read, static[:, 1:], lagged[:, 1:])
    if defect:
        from .base_probe_sparse_defect import estimate
        extra_fields["defect"] = estimate(
            M, K, mass_lu.solve, lu.solve, read, forcing, times, square, modes, force,
            static[:, 1:], lagged[:, 1:], data["mass_per_s"], data["stiffness_s"],
            np.diff(np.asarray(probe["windows_s"]))[:, 0]+2*endpoint)
    if per_ms is not None:
        retained = allowances(square, read @ modes, force, np.diff(ends)[:, 0]*dt, dt)
        # The correction is a sum of filtered ramps and steps. Their second
        # derivatives away from a knot do not bound a window crossing that
        # knot. Instead take the endpoint difference of first derivatives.
        slope = abs(read @ static[:, 1:]).sum()+abs(read @ lagged[:, 1:]).sum()/tau
        allowance = retained.sum(axis=1)+2*slope/(np.diff(ends)[:, 0]*dt)*dt**2/8
        extra_fields.update(interpolation_m=allowance.tolist())
    return dict(**extra_fields, cut_check=report, n=n, dofs=len(read), count=count, first_Hz=float(np.sqrt(square[0])/(2*np.pi)),
                offsets_s=list(offsets), predicted_m=means.tolist(), correction_m=correction.tolist(),
                corrected_m=(means+correction).tolist(), remainder_m=float(amplitudes.sum()),
                first_omitted_Hz=float(np.sqrt(omitted)/(2*np.pi)), window_bound_m=local.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", nargs="+", type=int, default=[1, 2, 3, 4])
    parser.add_argument("--counts", nargs="+", type=int, default=[9, 48])
    parser.add_argument("--check-cut", action="store_true")
    args = parser.parse_args()
    for n in args.n:
        for count in args.counts:
            try:
                row = study(n, count, check_cut=args.check_cut)
            except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
                row = dict(n=n, count=count, unresolved=str(exc))
            print(json.dumps(row, allow_nan=False), flush=True)
