"""Cross-check the frozen unpinned pitch by integrating support moments."""
import argparse
import json
import numpy as np

from .fixture_initial_ramp import prepare
from .fixture_mass_aperture import geometry, readout
from .fixture_mass_rk import integrate, model
from .fixture_mass_space import in_plane, remesh
from .fixture_transfer import SIZE


def window_kernel(x, alpha, duration, gate):
    """Convolve unit angular acceleration with the exposure at ramp fraction x."""
    left, right = gate
    t = duration*np.asarray(x)
    def area(edge):
        h = np.maximum(edge-t, 0.)
        z = alpha*h
        # Uniform series for the short gates used in this comparison.
        if np.max(abs(z)) > .01:
            raise ValueError("expected alpha times duration below .01")
        return h*h*(.5+z*(-1/6+z*(1/24+z*(-1/120+z*(1/720+z*(-1/5040+z/40320))))))
    return duration*(area(right)-area(left))/(right-left)


def components(sol, moments, alpha, duration, gate):
    left, right = np.array(gate)/duration
    probes = np.stack((moments["pads"], moments["stop"]))
    nodes, weights = np.polynomial.legendre.leggauss(8)
    parts = np.zeros(2)
    cuts = np.unique(np.r_[sol.t, left, right])
    for a, b in zip(cuts[:-1], cuts[1:]):
        times = a+(b-a)/2*(nodes+1.)
        u = sol.sol(times)[:probes.shape[1]]
        parts += ((probes @ u) @ (weights*window_kernel(times, alpha, duration, gate)))*((b-a)/2)
    pitch, = readout(sol, moments["pitch"][None, :], (left, right))
    return dict(pads_nrad=parts[0], stop_nrad=parts[1], pitch_nrad=pitch,
                discrepancy_nrad=pitch-parts.sum())


def angular_weights(body, operators):
    """Return nrad pitch per metre and nrad/s² per metre from each vertical support."""
    xyz, _, edges = geometry(body)
    nodes = np.vstack((xyz, xyz[np.asarray(edges)].mean(axis=1)))
    r = np.cross([0., 1., 0.], nodes-SIZE/2).ravel()
    mass = operators["mass"]
    inertia = 2700.*np.prod(SIZE)*(SIZE[0]**2+SIZE[2]**2)/12
    if not np.isclose(r @ (mass @ r), inertia, atol=0., rtol=1.e-11):
        raise ValueError("unexpected mass inertia")
    w = 1.e9*r/inertia
    return dict(pitch=mass @ w, pads=-(operators["pads"].T @ w),
                stop=-(operators["stop"].T @ w))


def check(layers=2, plane_factor=1, beta=1.8e-8, tolerance=1.e-8, reverse=False):
    if not 0 <= beta < np.inf or not 1.e-13 <= tolerance < 1.:
        raise ValueError("nonnegative beta and tolerance in [1e-13, 1) required")
    run = prepare()
    if "unresolved" in run:
        return run
    case = remesh(in_plane(run, plane_factor), layers, reverse)
    operators, bodies = {}, []
    try:
        dynamics, probe, residual = model(case, operators=operators, unpin=True,
                                          geometry=lambda body, free, volume: bodies.append(body))
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    moments = angular_weights(bodies[0], operators)
    gate, duration = (5.e-7, 1.5e-6), 6.e-6
    out = dict(mechanical=case["mechanical"], gate_s=gate, duration_s=duration,
               initial_residual_N=residual, beta_s=beta, tolerance=tolerance, reverse_z=reverse)
    for name, alpha in (("baseline", 0.), ("damped", 635.18)):
        row = dict(alpha_per_s=alpha)
        out[name] = row

        def observe(sol):
            row.update(components(sol, moments, alpha, duration, gate))

        try:
            row.update(integrate(dynamics(alpha, beta, True), probe, duration, gate, tolerance,
                                 observe=observe))
        except ArithmeticError as exc:
            return dict(out, unresolved=str(exc))
    out["change"] = {key: out["damped"][key]-out["baseline"][key]
                     for key in ("pitch_nrad", "pads_nrad", "stop_nrad", "discrepancy_nrad")}
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layers", type=int, default=2)
    p.add_argument("--plane-factor", type=int, default=1)
    p.add_argument("--beta", type=float, default=1.8e-8)
    p.add_argument("--tolerance", type=float, default=1.e-8)
    p.add_argument("--reverse", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
