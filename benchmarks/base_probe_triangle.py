"""Independent ramp superposition for the base probe's triangular axial acceleration."""
import numpy as np


def triangle(windows, tau):
    """Closed-form gate means in metres for this fixed zero-state pulse only."""
    w = np.sqrt(np.longdouble(12000))
    windows = np.asarray(windows, np.longdouble)
    if not 0 < tau < np.inf or not np.all(np.diff(windows) > 0):
        raise ValueError("positive sensor lag and gate durations required")
    tau = np.longdouble(tau)
    area = np.zeros_like(windows)
    # Unit peak at 7 ms, return to zero at 20 ms. The transfer from
    # acceleration to the probe before filtering is -1/(s^2+12000).
    for corner, jump in ((0, 1/7), (7, -1/7-1/13), (20, 1/13)):
        t = np.maximum(windows-np.longdouble(corner)/1000, 0.)
        x, r = w*t, w*tau
        filtered_ramp = t+tau*np.expm1(-t/tau)
        filtered_sine = (np.sin(x)-r*np.cos(x)+r*np.exp(-t/tau))/(1+r*r)
        response = -(filtered_ramp-filtered_sine/w)/(w*w)
        primitive = -(t*t/2-2*(np.sin(x/2)/w)**2)/(w*w)
        # Integrate tau*y' + y = u from each ramp start.
        area += 1000*jump*(primitive-tau*response)
    return (np.diff(area)/np.diff(windows))[:, 0].astype(float)


def envelope(windows, impulse, a, b):
    """Enclose the filtered means using linear interpolation in time constant."""
    left, right = triangle(windows, a), triangle(windows, b)
    # The second lag derivative is twice the three-stage filtered
    # acceleration. Bound it pointwise or integrate filtered velocity.
    widths = np.diff(windows)[:, 0]
    second = np.minimum(2*(1+np.sqrt(12000.)*impulse), 4*impulse/widths)
    remainder = second*(b-a)**2/8
    return np.minimum(left, right)-remainder, np.maximum(left, right)+remainder
