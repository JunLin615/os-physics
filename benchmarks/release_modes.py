"""Two dissimilar slabs driven by a translating harmonic and a linear pulse."""
import json
import math

import numpy as np
from scipy.linalg import block_diag, eigh


def _layer(layer, count, wave):
    k, capacity, depth, resistance, rear = layer
    if (not all(0 < x < math.inf for x in (k, capacity, depth))
            or not 0 <= resistance < math.inf or rear not in ("fixed", "insulated")):
        raise ValueError("positive layer properties and valid resistance and rear required")
    h = depth/count
    B = np.diff(np.eye(count+1), axis=0)
    K = B.T @ B
    M = (np.diag(3*K.diagonal())-K)*h/6
    n = count if rear == "fixed" else count+1
    return k*(K/h+wave**2*M)[:n, :n], capacity*M[:n, :n]


def _ramp(z):
    # Integral of 2x exp(-zx) on x in [0,1]. Avoid cancellation near zero.
    small = abs(z) < .125
    result = np.empty_like(z)
    u = z[~small]
    result[~small] = 2*(1-(1+u)*np.exp(-u))/(u*u)
    term = np.ones_like(z[small])
    result[small] = term
    for j in range(1, 13):
        term *= -z[small]/j
        result[small] += 2*term/(j+2)
    return result


def _system(a, b, duration_s, wave_rad_m, speed_m_s, divisions, *, separated=False):
    if (type(divisions) is not int or divisions < 1 or not 0 < duration_s < math.inf
            or not 0 <= wave_rad_m < math.inf or not math.isfinite(speed_m_s)):
        raise ValueError("positive divisions and duration, finite wave and speed required")
    ka, ma = _layer(a, divisions, wave_rad_m)
    kb, mb = _layer(b, divisions, wave_rad_m)
    total = a[3]+b[3]
    if not 0 < total < math.inf:
        raise ValueError("positive finite total resistance required")
    K, M = block_diag(ka, kb), block_diag(ma, mb)
    front = [0, len(ka)]
    jump = np.zeros(len(K))
    jump[front] = [1., -1.]
    if not separated:
        K += np.outer(jump, jump)/total
    return K, M, front, np.array([b[3]/total, a[3]/total])


def response(a, b, duration_s, wave_rad_m, speed_m_s, divisions):
    """Return complex cosine+i*sine surface rises in K per J/m² at cutoff."""
    K, M, front, fractions = _system(a, b, duration_s, wave_rad_m, speed_m_s, divisions)
    rates, basis = eigh(K, M)
    trace = basis[front]
    forcing = trace.T @ fractions
    angle = wave_rad_m*speed_m_s*duration_s
    signal = _ramp(rates*duration_s+1j*angle)*np.exp(1j*angle)
    return trace @ (forcing*signal)


if __name__ == "__main__":
    for v in (1., 25.):
        for n in (8, 16, 32, 64, 128):
            values = response((9., 1e6, .0001, 3e-5, "fixed"), (1., 1e6, .0001, 1e-5, "fixed"),
                              .001, math.tau/.001, v, n)
            print(json.dumps(dict(divisions=n, speed_m_s=v, cosine=values.real.tolist(),
                                  sine=values.imag.tolist()), allow_nan=False))
