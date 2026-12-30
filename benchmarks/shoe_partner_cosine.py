"""Sliding strip with insulated transverse cosine modes and a half-space shoe."""
import argparse
import json

import numpy as np

from .shoe_partner_normal import response
from .shoe_partner_square import CAP, L, YIELD


def project(count, u, distance):
    """Exchange in W/(m² K) and extra sliding energy density per metre.

    Use normalized y in [0, 1] and basis 1, sqrt(2) cos(j pi y).
    The fields are uniform in z. The sheet coordinate is y-u/L.
    """
    j = np.tile(np.arange(count), 2)
    norm = np.where(j == 0, 1., np.sqrt(2.))
    shift = np.repeat([0., u/L], count)
    width = 1-u/L
    phase = j*((1+u/L)/2-shift)
    weights = norm*np.repeat([1., -1.], count)
    # Cosine product to sum, integrated around the footprint midpoint.
    G = np.zeros((2*count, 2*count))
    for sign in (1, -1):
        G += np.cos(np.pi*(phase[:, None]+sign*phase))*np.sinc(
            (j[:, None]+sign*j)*(width/2))
    G *= 5e3*width*np.outer(weights, weights)
    left = u+YIELD
    length = max(0., min(YIELD, distance-left))
    q = (CAP*length/L*norm*np.cos(np.pi*j*((left+.5*length)/L-shift))
         *np.sinc(j*(.5*length/L)))
    return G, q


def study(count=32, bins=128, distance=.002, share=.8723134332533325):
    """One startup ramp followed by equal full-width return intervals."""
    if (type(count) is not int or count < 1 or type(bins) is not int or bins < 1
            or not 2*YIELD < distance <= L or not 0. <= share <= 1.):
        raise ValueError("positive counts, stroke above twice yield and unit share required")
    rates = np.tile(1e-5*(np.arange(count)*np.pi/L)**2, 2)
    speed = distance/.001
    ramp = YIELD/speed
    dt = (.001-2*ramp)/bins
    half = (np.arange(bins+1)+.5)*dt
    R = response(half, rates)
    memory = np.diff(R, axis=0)
    power = np.empty((bins, len(rates)))
    out = work = defect = peak = 0.
    fractions = np.repeat([share, 1-share], count)

    def solve(t, past, H, duration):
        nonlocal out, work, defect, peak
        G, load = project(count, distance-speed*t, distance)
        Q = speed*load*fractions
        # T = past + H (Q - G T), diagonal H per mode.
        T = np.linalg.solve(np.eye(len(H))+H[:, None]*G, past+H*Q)
        exchange = G @ T
        # RMS jump over the full area, extended by zero off the overlap.
        peak = max(peak, float(np.sqrt((T @ exchange)/1e4)))
        out += exchange[0]*duration*L**2
        work += (Q[0]+Q[count])*duration*L**2
        defect += abs(exchange[0]+exchange[count])*duration*L**2
        return Q-exchange

    # First yield distance has zero contrast. Next, the extra strip
    # widens linearly. The whole strip then translates at constant width.
    start = solve(1.5*ramp, 0., response(.5*ramp, rates), ramp)
    seed = (response(half[:-1]+ramp, rates)-R[:-1])*start
    for i in range(bins):
        past = seed[i]+(memory[:i]*power[:i][::-1]).sum(axis=0)
        power[i] = solve(2*ramp+half[i], past, R[0], dt)
    end = (response(.001-ramp, rates)-response(.001-2*ramp, rates))*start
    end += (np.diff(response(np.arange(bins+1)*dt, rates), axis=0)*power[::-1]).sum(axis=0)
    # Diagnostic samples only, not a bound on the continuous minimum.
    y = np.linspace(0., 1., 1001)
    basis = np.sqrt(2.)*np.cos(np.pi*np.outer(y, np.arange(count)))
    basis[:, 0] = 1.
    field = basis @ end.reshape(2, count).T
    return dict(modes_per_body=count, bins_after_ramp=bins, distance_m=distance, share=share,
                reset_minus_carried=dict(work_J=float(work), shoe_out_J=float(out),
                                         peak_jump_rms_K=peak, exchange_defect_J=float(defect),
                                         end_modal_K=end.tolist(),
                                         end_min_1001_K=field.min(axis=0).tolist(),
                                         sheet_balance_J=float(1e3*L**2*end[count]-(1-share)*work-out)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=32)
    parser.add_argument("--bins", type=int, default=128)
    parser.add_argument("--distance", type=float, default=.002)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
