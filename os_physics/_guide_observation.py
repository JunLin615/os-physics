"""Signed linear pressure observations with a nonnegative exact field."""
import numpy as np


def observations(weights, width, duration, centers, slack_Pa, square, integrated):
    """Per panel, intersect the pressure ball with pixel positivity and slack.

    centers contain pixel means at the time knots. integrated gives the
    exact time-integrated trial centers for force and both moments.
    """
    if not isinstance(weights, dict):
        raise ValueError("readouts needs an object of pixel gain arrays")
    panels, count = len(square), centers.shape[1]
    area = (width/count)**2
    fraction = (.5-1/(6*(2*np.arange(panels)+1)))[:,None,None]
    mean = centers[:-1]+fraction*(centers[1:]-centers[:-1])
    half = .5*np.minimum(slack_Pa[:-1],slack_Pa[1:])

    def bound(gain, center, subpixel=0.):
        norm2 = area*np.sum(gain**2)+subpixel
        if not norm2:
            return [0.,0.]
        answer = []
        for sign in (-1.,1.):
            delta = np.sqrt(square*norm2)
            # Every positive dual scale gives a valid bound. Include the
            # optimum for the unconstrained ball, then probe larger values.
            for factor in (1.,2.,4.,8.,16.,32.):
                scale = factor*np.sqrt(square/norm2)
                a = mean+sign*scale[:,None,None]*gain
                # a² - max(0,a-half)², factored on the positive branch.
                cost = area*np.sum(np.where(a>half, half*(2*a-half), a*a),axis=(1,2))
                penalty = square+scale**2*norm2-cost
                estimate = np.divide(penalty,2*scale,out=delta.copy(),where=scale>0.)
                delta = np.minimum(delta,estimate)
            answer.append(float(center+sign*duration*delta.mean()))
        return answer

    force, *moment = integrated
    unit = np.ones((count,count))
    limits = bound(unit,force)
    limits[0] = max(0.,limits[0])
    arm = width*((np.arange(count)+.5)/count-.5)
    arms = (unit*arm[:,None],unit*arm)
    moment_limits = [bound(g,c,area*width**2/12) for g,c in zip(arms,moment)]
    channels = {}
    for name, values in weights.items():
        if not isinstance(name,str) or not name:
            raise ValueError("readout name must be a nonempty string")
        gain = np.asarray(values)
        if gain.shape != unit.shape or gain.dtype.kind not in "iuf" or not np.isfinite(gain).all():
            raise ValueError("each readout needs a finite pixels by pixels matrix")
        gain = gain.astype(float)
        center = duration*area*np.sum(gain*mean)/panels
        pair = bound(gain,center)
        if gain.min() >= 0:
            pair[0] = max(0.,pair[0])
        if gain.max() <= 0:
            pair[1] = min(0.,pair[1])
        channels[name] = pair
    return dict(impulse_N_s=limits, centered_moment_N_m_s=moment_limits,
                weighted_impulse_N_s=channels)
