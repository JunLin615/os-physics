"""Signed linear pressure observations with a nonnegative exact field."""
import numpy as np
from numpy.polynomial import legendre


def _split(spec, width, count, smooth):
    """Yield two extremal gains, their center corrections and squared tails."""
    if set(spec) != {"axis", "split_m", "low_gain", "high_gain"} or spec["axis"] not in ("y","z"):
        raise ValueError("split readout needs axis y or z, split_m, low_gain and high_gain")
    for key in ("split_m", "low_gain", "high_gain"):
        pair = spec[key]
        if (not isinstance(pair,(tuple,list)) or len(pair) != 2 or
                not all(type(x) in (float,int) and np.isfinite(x) for x in pair) or pair[0]>pair[1]):
            raise ValueError(f"{key} needs two ordered finite values")
    if not 0 <= spec["split_m"][0] <= spec["split_m"][1] <= width:
        raise ValueError("split_m outside face")
    field, pixels = smooth
    # Integrate the smooth part along the orthogonal direction first.
    x,w = legendre.leggauss(len(field))
    profile = (field if spec["axis"]=="y" else field.T) @ (w/2)
    coeff = np.linalg.solve(legendre.legvander(x,len(x)-1),profile)
    primitive = legendre.legint(coeff)
    for side in (0,1):
        a,b = spec["low_gain"][side], spec["high_gain"][side]
        # P >= 0 so a single position extremizes the integral for any P.
        split = spec["split_m"][side if a >= b else 1-side]/width
        portion = np.clip(count*split-np.arange(count),0.,1.)
        gain = np.tile(portion*a+(1-portion)*b,(count,1))
        if spec["axis"] == "y":
            gain = gain.T
        left, cut, right = legendre.legval([-1,2*split-1,1],primitive)
        exact = (a*(cut-left)+b*(right-cut))/2
        correction = width**2*(exact-np.mean(pixels*gain))
        tail = width**2*(a-b)**2*np.mean(portion*(1-portion))
        yield gain, correction, tail, a, b


def _kernel(rows, duration, panels):
    """Fold a linear shutter about the peak and integrate per half-panel."""
    values = np.asarray(rows)
    if (values.ndim != 2 or values.shape[1] != 2 or len(values)<2
            or values.dtype.kind not in "iuf" or not np.isfinite(values).all()):
        raise ValueError("shutter needs [time_s,gain] rows")
    t,g = values.astype(float).T
    H = duration/2
    if not -H <= t[0] or not t[-1] <= H or not np.all(np.diff(t)>0) or np.any(g<0):
        raise ValueError("increasing shutter times inside the window and nonnegative gains required")
    # Split at every knot of either orientation. The folded shutter is
    # affine on each open subinterval and zero outside the supplied span
    # in each orientation. Two Gauss points integrate through degree three.
    edges = np.linspace(0.,H,panels+1)
    cuts = np.unique(np.r_[edges,abs(t)])
    mid = (cuts[:-1]+cuts[1:])/2
    q = mid[:,None]+np.diff(cuts)[:,None]*np.array([-1.,1.])/(2*np.sqrt(3))
    g = (np.interp(q,t,g,left=0.,right=0.)+np.interp(-q,t,g,left=0.,right=0.))/2
    ids = np.searchsorted(edges,cuts[:-1],side="right")-1
    a,b = edges[ids,None],edges[ids+1,None]
    fraction = (q-a)*(q+a)/((b-a)*(b+a))
    def integrate(data):
        return np.bincount(ids,np.diff(cuts)*data.mean(axis=1),minlength=panels)/np.diff(edges)
    return integrate(g),integrate(g*fraction),integrate(g*g)


def _timed(spec,width,duration,centers,smooth,bound):
    """Opposite-signed halves with separate nonnegative shutters."""
    base = spec.copy()
    panels,count = len(centers)-1,centers.shape[1]
    if not {"low_shutter","high_shutter"} <= set(base):
        raise ValueError("supply both shutters")
    kernels = [_kernel(base.pop(key),duration,panels) for key in ("low_shutter","high_shutter")]

    def integrate(v,kernel):
        a,b,_ = kernel
        return duration*np.mean(a[:,None,None]*v[:-1]+b[:,None,None]*(v[1:]-v[:-1]),axis=0)

    weighted = [tuple(integrate(v,kernel) for v in smooth) for kernel in kernels]
    answer = []
    # Reuse the exact spatial correction separately on each detector.
    for side,(_,_,_,low,high) in enumerate(_split(base,width,count,weighted[0])):
        if low>0 or high<0:
            raise ValueError("timed readout requires low_gain <= 0 <= high_gain")
        split = base["split_m"][1-side]
        center = 0.
        mean = np.zeros((panels,count,count))
        norm2 = np.zeros(panels)
        for i,(a,b) in enumerate(((low,0.),(0.,high))):
            channel = dict(base,split_m=[split,split],low_gain=[a,a],high_gain=[b,b])
            gain,corr,tail,_,_ = next(_split(channel,width,count,weighted[i]))
            first,_,second = kernels[i]
            area = (width/count)**2
            center += area*np.sum(integrate(centers,kernels[i])*gain)+corr
            mean += first[:,None,None]*gain
            # Disjoint spatial masks even when a pixel straddles the edge.
            norm2 += second*(area*np.sum(gain**2)+tail)
        answer.append(bound(mean,center,norm2=norm2)[side])
    return answer


def observations(weights, width, duration, centers, slack_Pa, square, integrated, *, smooth=None):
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

    def bound(gain, center, subpixel=0., *, norm2=None):
        if norm2 is None:
            norm2 = area*np.sum(gain**2)+subpixel
        if not np.any(norm2):
            return [0.,0.]
        answer = []
        for sign in (-1.,1.):
            delta = np.sqrt(square*norm2)
            # Every positive dual scale gives a valid bound. Include the
            # optimum for the unconstrained ball, then probe larger values.
            for factor in (1.,2.,4.,8.,16.,32.):
                scale = factor*np.sqrt(np.divide(square,norm2,out=np.zeros_like(square),where=norm2>0))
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
    raw = smooth
    if smooth is not None:
        smooth = [duration*np.mean(v[:-1]+fraction*(v[1:]-v[:-1]),axis=0) for v in smooth]
    channels = {}
    for name, values in weights.items():
        if not isinstance(name,str) or not name:
            raise ValueError("readout name must be a nonempty string")
        if isinstance(values,dict):
            if "low_shutter" in values or "high_shutter" in values:
                channels[name] = _timed(values,width,duration,centers,raw,bound)
                continue
            pair = []
            for side, (gain, correction, tail, a, b) in enumerate(_split(values,width,count,smooth)):
                center = duration*area*np.sum(gain*mean)/panels+correction
                end = bound(gain,center,tail)[side]
                if side == 0 and min(a,b) >= 0:
                    end = max(0.,end)
                if side == 1 and max(a,b) <= 0:
                    end = min(0.,end)
                pair.append(end)
            channels[name] = pair
            continue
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
