"""Independent insulated thin-plate modal reference for sliding feedback."""
import json

import numpy as np
from scipy.integrate import solve_ivp


def averages(n, centre, width):
    """Mean and Gram matrix of normalized cosines on an interval of a unit axis."""
    k = np.arange(n+1)
    z = np.arange(2*n+1)
    avg = np.cos(np.pi*z*centre)*np.sinc(z*width/2)
    scale = np.where(k == 0, 1., np.sqrt(2.))
    gram = .5*(avg[np.add.outer(k, k)]+avg[np.abs(np.subtract.outer(k, k))])
    return scale*avg[:n+1], gram*np.outer(scale, scale)


def compare(n, rtol=1e-8, gain_N_K=2.):
    """Mode indices 0..n per axis. Integrate energy and exposure in the state."""
    if (type(n) is not int or n < 0 or not 1e-12 <= rtol < 1
            or not np.isfinite(gain_N_K) or gain_N_K < 0):
        raise ValueError("check mode index, tolerance and nonnegative gain")
    sensor = np.outer(averages(n, .9, .1)[0], averages(n, .37, .1)[0])
    y, Y = averages(n, .37, .2)
    wave2 = (np.pi*np.arange(n+1)/.01)**2
    rates = 1e-5*np.add.outer(wave2, wave2)

    def rhs(t, state):
        shoe = state[0]
        modes = state[1:-2].reshape(sensor.shape)
        normal = 10.+gain_N_K*shoe
        if normal <= 0:
            raise ArithmeticError("open contact")
        x, X = averages(n, .9-8*abs(t-.1), .2)
        mean = np.outer(x, y)
        # Plate extraction depends on the entire local temperature field.
        contact = .001*normal*(shoe*mean-X @ modes @ Y.T)
        half = .008*normal
        plate = (half*mean+contact)/.1-rates*modes
        return np.r_[(half-contact[0, 0])/.01, plate.ravel(), 2*half, (sensor*modes).sum()]

    state = np.zeros(sensor.size+3)
    rows = []
    for a, b in ((0., .075), (.075, .1), (.1, .125), (.125, .2)):
        sol = solve_ivp(rhs, (a, b), state, method="DOP853", rtol=rtol, atol=rtol*1e-5)
        if not sol.success:
            return dict(n=n, rtol=rtol, history=rows, unresolved=sol.message)
        old, state = state, sol.y[:, -1]
        rows.append(dict(end_s=b, calls=sol.nfev, shoe_K=float(state[0]), work_J=float(state[-2]),
                         defect_J=float(state[-2]-.01*state[0]-.1*state[1]),
                         mean_K=float((state[-1]-old[-1])/(b-a)),
                         end_K=float(sensor.ravel() @ state[1:-2])))
    return dict(n=n, rtol=rtol, gain_N_K=gain_N_K, history=rows)


if __name__ == "__main__":
    for m in (4, 8, 16, 32, 48):
        print(json.dumps(compare(m), allow_nan=False), flush=True)
