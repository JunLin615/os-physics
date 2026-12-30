"""Independent side correction on the causal plane-strain interval of pulse seven."""
import argparse
import json
from math import hypot, sqrt

import numpy as np
from numpy.polynomial.legendre import Legendre
from scipy.linalg import eigvalsh, expm
from scipy.special import roots_jacobi
from scipy.sparse import bmat, csr_matrix, diags, kron

from .base_probe_arrival import ACC, INITIAL_NM, TAU, TICKS, request
from .base_probe_wave import Pulse, echoes
from os_physics.project import run
from .base_probe_arrival_clock import ARRIVAL, JERK, SIDE

END = hypot(.2, .044)/sqrt(1920.)
GATES = np.array([[4570, 4600], [4610, 4640], [4640, 4670]])  # microseconds


def line(length, cells, order):
    """Shared Lobatto endpoints, diagonal quadrature and weighted gradient."""
    polynomial = Legendre.basis(order)
    roots = roots_jacobi(order-1, 1, 1)[0] if order > 1 else []
    nodes = np.r_[-1., roots, 1.]
    size = length/cells
    weights = size/(order*(order+1)*polynomial(nodes)**2)
    delta = nodes[:, None]-nodes
    np.fill_diagonal(delta, 1.)
    products = np.prod(delta, axis=1)
    d = 2/size*products[:, None]/products[None, :]/delta
    np.fill_diagonal(d, 0.)
    np.fill_diagonal(d, -d.sum(axis=1))
    mass = np.zeros(cells*order+1)
    g = np.zeros((len(mass), len(mass)))
    k = np.zeros_like(g)
    for j in range(cells):
        s = slice(j*order, (j+1)*order+1)
        mass[s] += weights
        g[s, s] += weights[:, None]*d
        k[s, s] += d.T @ (weights[:, None]*d)
    x = np.r_[((np.arange(cells)[:, None]+(nodes[:-1]+1)/2)*size).ravel(), length]
    return x, mass, g, k


def acceleration(cells, order):
    """Negative mass-inverted Navier stiffness, x=0 clamped and other edges natural."""
    x, mx, gx, kx = line(.2, 2*cells, order)
    _, my, gy, ky = line(.1, cells, order)
    mx, gx, kx = mx[1:], gx[1:, 1:], kx[1:, 1:]
    xx, yy = kron(kx, diags(my)), kron(diags(mx), ky)
    cross = kron(csr_matrix(gx.T), gy)+kron(csr_matrix(gx), gy.T)
    k = bmat([[3*xx+yy, cross], [cross.T, xx+3*yy]], format="csr")
    operator = -640*diags(1/np.tile(np.kron(mx, my), 2)) @ k
    # Norm of the two mixed terms <= 2 sqrt(X Y) per component pairing.
    upper = 4*640*sum(eigvalsh(a, np.diag(m))[-1] for a, m in ((kx, mx), (ky, my)))
    return x[1:], my, operator.tocsr(), upper


def readout(cells, order):
    y, *_ = line(.1, cells, order)
    j = int(.073*cells/.1)
    s = slice(j*order, (j+1)*order+1)
    local = y[s]
    weights = np.zeros_like(y)
    for a, node in enumerate(local):
        others = np.delete(local, a)
        weights[j*order+a] = np.prod((.073-others)/(node-others))
    return weights


def loads(x, t, top_mass):
    """Minus top plane traction divided by rho and edge-normal quadrature weight."""
    slopes = np.diff(ACC, axis=1)*1000/np.diff(TICKS)
    jumps = np.diff(slopes, axis=1, prepend=0.)
    result = np.zeros((2, len(t), len(x)))
    for i, speed in enumerate((sqrt(1920.), sqrt(640.))):
        for start, jerk in zip(np.array(TICKS[:-1])/10000, jumps[i], strict=True):
            for sign, path in ((1, x), (-1, .4-x)):
                age = np.maximum(0., (t-start)[:, None]-path/speed)
                result[1-i] += sign*640*jerk*age**2/(2*speed*top_mass)
    return result


def base(t):
    slopes = np.diff(ACC, axis=1)*1000/np.diff(TICKS)
    jumps = np.diff(slopes, axis=1, prepend=0.)
    return np.maximum(0., t[:, None]-np.array(TICKS[:-1])/10000)**3 @ jumps.T/6


def normal():
    age = np.maximum(GATES*1e-6-ARRIVAL, 0.)
    area = 2*JERK*(age**4/24-TAU*age**3/6+TAU**2*age**2/2
                   -TAU**3*age-TAU**4*np.expm1(-age/TAU))
    return (np.diff(area)/np.diff(GATES)*1e6).ravel()


def compare(absolute):
    data = request(12)
    for probe in data["relative_probes"].values():
        probe["windows_s"] = (GATES*1e-6).tolist()
    result = run(data, "base_history")["relative_probes"]
    delta = []
    for i, axis in enumerate("xy"):
        candidate, = result[axis]["candidates"]
        # The auxiliary 5 ms echo is outside every gate, so this returns
        # only the negative base translation and the initial sensor memory.
        edges = np.unique(GATES)
        pulse = Pulse(tuple(t/10 for t in TICKS), ACC[i], tuple(edges/1000),
                      TAU, INITIAL_NM[i]*1e-9)
        baseline = echoes(pulse)[np.searchsorted(edges, GATES[:, 0])]
        delta.append(np.asarray(candidate["predicted_m"])-baseline-absolute[:, i])
    return np.array(delta).T.tolist()


def study(cells=10, order=4, step_us=5, direct=False, check=False):
    if type(cells) is not int or cells < 1 or type(order) is not int or order < 1:
        raise ValueError("positive integral cell count and polynomial degree required")
    if type(step_us) is not int or step_us < 1 or np.any(GATES % step_us):
        raise ValueError("microsecond step must divide all gate endpoints")
    x, my, operator, upper = acceleration(cells, order)
    h = step_us*1e-6
    if h*h*upper >= 12:
        raise ValueError("time step exceeds fourth-order recurrence stability check")
    times = h*np.arange(GATES.max()//step_us+1)
    if times[-1] >= END:
        raise ValueError("gate outside causal plane-strain interval")
    if direct:
        # Each translation is in the nullspace before removing the root.
        lift = np.repeat(np.eye(2), len(x)*len(my), axis=0)
        drive = base(times)
        root = -(operator @ lift)
    else:
        traction = loads(x, times, my[-1])

    def add_force(vector, j, factor):
        if direct:
            vector += factor*(root @ drive[j])
        else:
            vector.reshape(2, len(x), -1)[:, :, -1] += factor*traction[:, j]

    weights = readout(cells, order)
    previous = np.zeros(operator.shape[0])
    current = previous.copy()
    tip = np.zeros((len(times), 2))
    for j in range(len(times)-1):
        acc = operator @ current
        add_force(acc, j, 1.)
        nxt = 2*current-previous+h*h*(acc+h*h/12*(operator @ acc))
        add_force(nxt, j+1, h*h/12)
        add_force(nxt, j, -h*h/6)
        add_force(nxt, max(0, j-1), h*h/12)
        previous, current = current, nxt
        tip[j+1] = current.reshape(2, len(x), -1)[:, -1] @ weights

    # Continuous lag on the linearly interpolated tip correction, then area.
    transfer = expm(h*np.array([[0., 1., 0., 0.], [0., -1/TAU, 1/TAU, 0.],
                                [0., 0., 0., 1.], [0., 0., 0., 0.]]))[:2]
    state = np.zeros((2, 2))
    areas = [state[0]]
    for a, b in zip(tip, tip[1:]):
        state = transfer @ np.vstack((state, a, (b-a)/h))
        areas.append(state[0])
    sampled = np.array(areas)[GATES//step_us]
    means = (sampled[:, 1]-sampled[:, 0])/np.diff(GATES)*1e6
    plane = normal()
    if direct:
        means[:, 0] -= plane
    report = dict(direct=direct, normal_mean_m=plane.tolist(), cells=[2*cells, cells],
                  degree=order, step_us=step_us, first_side_s=SIDE, next_side_s=END,
                  gates_us=GATES.tolist(), stability_number=float(h*h*upper),
                  side_mean_m=means.tolist())
    if check:
        report["tetra12_minus_plane_m"] = compare(means+np.column_stack((plane, np.zeros_like(plane))))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=10)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--step-us", type=int, default=5)
    parser.add_argument("--direct", action="store_true", help="prescribe moving root on full plane")
    parser.add_argument("--check", action="store_true", help="compare full 12-cell base_history")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
