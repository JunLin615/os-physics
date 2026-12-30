"""Transfer grid temperatures and optional curvature bounds to an area sensor."""
import numpy as np
from numpy.polynomial import legendre

from .stop_motion import _table
from .stop_guide import _number


def _axis(coords,length,n):
    values = np.asarray(coords)
    if values.ndim!=1 or len(values)<2:
        raise ValueError("need at least two coordinates per axis")
    knots = _table(values,values.shape,"grid coordinates")
    if knots[0]!=0 or knots[-1]!=length or np.any(np.diff(knots)<=0):
        raise ValueError("grid must increase from zero to the full dimension")
    x,w = legendre.leggauss(n)
    width = np.diff(knots)/length
    u,w = (1+x)/2,w/2
    local = knots[:-1,None]/length+width[:,None]*u
    interp = legendre.legvander(2*local-1,n-1) @ np.linalg.inv(legendre.legvander(x,n-1))
    weights = width[:,None,None]*w[None,:,None]*interp/np.sqrt(w)
    # Each row contracts one normalized polynomial coordinate against
    # all linear hats. n Gauss points integrate every such product.
    result = np.zeros((n,len(knots)))
    result[:,:-1] += np.einsum("ijk,j->ki",weights,1-u)
    result[:,1:] += np.einsum("ijk,j->ki",weights,u)
    # Cell constants and quadratic interpolation-error shapes u(1-u).
    return result,width,weights.sum(axis=1).T,np.einsum("ijk,j->ki",weights,u*(1-u))


def _curvature(bounds,size,sphere,widths,flat,bubbles,tail,reflection,scale):
    cells = tuple(map(len,widths))
    limits = _table(bounds,(*cells,3,2),"curvature_K_m2")
    if np.any(limits[...,0]>limits[...,1]):
        raise ValueError("need ordered curvature_K_m2 intervals")
    # Telescoping the three linear interpolation operators preserves
    # each 1D curvature interval since all interpolation weights are positive.
    signed = 0.
    for i,(length,width) in enumerate(zip(size,widths)):
        h = length*width
        shape = [1]*4
        shape[i] = len(h)
        limits[...,i,:] *= .5*h.reshape(shape)**2
        maps = list(flat)
        maps[i] = bubbles[i]
        weights = np.einsum("ijk,ia,jb,kc->abc",sphere,*maps,optimize=True)
        signed -= np.sum(weights*limits[...,i,:].mean(axis=-1))

    def rms(amplitudes):
        # Independent uniform local coordinates, each bubble has mean
        # 1/6 and variance 1/180. Keep cross terms in the integrated square.
        square = (amplitudes.sum(axis=-1)/6)**2+(amplitudes**2).sum(axis=-1)/180
        return np.sqrt(np.einsum("ijk,i,j,k->",square,*widths))

    radius = rms(.5*(limits[...,1]-limits[...,0]))
    envelope = rms(np.max(abs(limits),axis=-1))
    error = abs(scale)*np.linalg.norm(sphere)*radius
    omitted = abs(scale)*(tail+reflection)*envelope
    return dict(increment_rad=float(scale*signed),uncertainty_rms_K=float(radius),
                envelope_rms_K=float(envelope),center_error_rad=float(error),
                remainder_rad=float(omitted),error_rad=float(error+omitted))


def _rms(values,widths):
    # Two Gauss points per axis. Sum positive squares without building
    # a dense volume mass matrix or a refined 3-D grid.
    total = 0.
    points = (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3))
    for a in points:
        yz = (1-a)*values[:-1]+a*values[1:]
        for b in points:
            z = (1-b)*yz[:,:-1]+b*yz[:,1:]
            for c in points:
                f = (1-c)*z[:,:,:-1]+c*z[:,:,1:]
                total += np.einsum("ijk,i,j,k->",f*f,*widths)/8
    return np.sqrt(total)


def transfer(spec,size,sphere,tail,reflection,scale):
    keys = {"x_m","y_m","z_m","increment_K"}
    optional = {"node_error_K","common_error_K","curvature_K_m2"}
    if not isinstance(spec,dict) or set(spec)-optional!=keys:
        raise ValueError("residual_grid needs x_m, y_m, z_m, increment_K and optional "
                         "node_error_K, common_error_K, curvature_K_m2")
    maps,widths,flat,bubbles = zip(*(_axis(spec[key],length,len(sphere))
                                     for key,length in zip(("x_m","y_m","z_m"),size)))
    shape = tuple(len(v)+1 for v in widths)
    increment = _table(spec["increment_K"],shape,"increment_K")
    error = _table(spec.get("node_error_K",np.zeros(shape)),shape,"node_error_K",True)
    bias = spec.get("common_error_K",0.)
    if not _number(bias) or bias<0:
        raise ValueError("need nonnegative common_error_K")
    weights = scale*np.einsum("ijk,ia,jb,kc->abc",sphere,*maps,optimize=True)
    rms = _rms(increment,widths)
    noise = _rms(error,widths)
    signed = np.sum(weights*increment)
    node = np.sum(abs(weights)*error)
    shared = bias*abs(weights.sum())
    # Orthogonal patch tails have exactly zero mean. Bound the remaining
    # strain reflection against a common offset as a single mode.
    shifted = rms
    if bias:
        # The maximum norm of increment plus constant bias is attained
        # at an endpoint. No nodal sign freedom for the common offset.
        shifted = max(_rms(increment+bias,widths),_rms(increment-bias,widths))
    omitted = abs(scale)*(tail*(rms+noise)+reflection*(shifted+noise))
    extra = {}
    error_rad = node+shared+omitted
    if "curvature_K_m2" in spec:
        curvature = _curvature(spec["curvature_K_m2"],size,sphere,widths,flat,bubbles,
                               tail,reflection,scale)
        extra["curvature"] = curvature
        signed += curvature["increment_rad"]
        omitted += curvature["remainder_rad"]
        error_rad += curvature["error_rad"]
    return dict(**extra,increment_rad=float(signed),node_error_rad=float(node),
                common_error_rad=float(shared),remainder_rad=float(omitted),
                error_rad=float(error_rad),
                rms_K=float(rms),node_rms_K=float(noise),sensitivity_rad_K=weights.tolist())
