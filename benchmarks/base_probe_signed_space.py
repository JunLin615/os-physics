"""Full A minus B under the central clock on P1 and independent Ritz spaces."""
from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import eigh

from .base_probe_gate_holdout import request
from .base_probe_panel import problem
from .base_probe_ritz import assemble, product
from .base_probe_ritz_time import reference
from .base_probe_witness import CASES
from .base_sync import _propagate


def point(p, vertex, axis):
    """Tensor row at x=200 mm with the two specified transverse mm coordinates."""
    y, z = np.polynomial.legendre.legvander(np.asarray(vertex)/50-1, p)
    return np.kron(axis, product(np.full(2*p, 2.), y, z))


def spectra(p, data, probe, *, read=point):
    if p is None:
        if read is not point:
            raise ValueError("P1 requires its own point rows")
        for name, sign in (("A", 1), ("B", -1)):
            mirror, vertex, _, gains, _ = CASES[name]
            (_, _, _, regions, _, _, square, _, _, _, _, force,
             projection, decay) = problem(0, drive=None, mirror=mirror)
            start, vertices, _ = regions[-1]
            row = start+1+vertices.index(vertex)
            yield (square, sign*projection[row], gains[0]*force[0]+gains[1]*force[1], decay)
        return

    mass, stiffness, load = assemble(p)
    square, modes = eigh(stiffness, mass)
    # Opposite drives on one common Ritz space. Reverse the sign of B's
    # drive and sum the two different point rows before propagation.
    _, a, _, gains, _ = CASES["A"]
    _, b, _, opposite, _ = CASES["B"]
    if not np.array_equal(gains, np.negative(opposite)):
        raise ValueError("opposite transverse drives required")
    row = read(p, a, probe["axis"])+read(p, b, probe["axis"])
    drive = np.asarray(data["base_m_s2"])*[0., *gains]
    force = -drive @ load.T @ modes
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    yield square, row @ modes, force, decay


def gate_means(p, assembly):
    data = request(False)
    probe = data["relative_probes"]["side"]
    times = data["times_s"]
    tau = probe["readout"]["tau_s"]
    # Common initial indication cancels. Do not round shifted labels to
    # binary64 for the high-precision integration of adjacent endpoints.
    samples = [Q(t)+Q(1, 100000) for pair in probe["windows_s"] for t in pair]
    long = np.asarray(samples[:6], float)
    means = np.full(5, Q(), object)
    check = np.zeros(3)
    counts = []
    for square, row, force, decay in assembly(p, data, probe):
        counts.append(len(square))
        values = reference(square, row, force, times, tau,
                           list(map(str, samples)), 60, decay=decay)
        means += [Q(str(x)) for x in values]
        area = _propagate(square, row, force, times, long, decay, tau, False, integrate=True)
        check += (area[1::2]-area[::2])/(long[1::2]-long[::2])
    return dict(counts=counts,
                means_pm=list(map(float, means*10**12)),
                contrasts_pm=[float((means[i]-means[i-1])*10**12) for i in (2, 4)],
                long_expm_minus_residues_pm=((check-means[:3].astype(float))*1e12).tolist())


def study(p):
    return dict(space="P1" if p is None else "Ritz", p=p, **gate_means(p, spectra))


if __name__ == "__main__":
    for p in (None, 2, 3, 4):
        print(json.dumps(study(p), allow_nan=False), flush=True)
