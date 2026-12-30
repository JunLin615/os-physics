"""Transfer rectilinear trilinear temperature increments to an area sensor."""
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
    return result,width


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
    if not isinstance(spec,dict) or set(spec)-{"node_error_K","common_error_K"}!=keys:
        raise ValueError("residual_grid needs x_m, y_m, z_m, increment_K and optional node_error_K, common_error_K")
    maps,widths = zip(*(_axis(spec[key],length,len(sphere))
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
    return dict(increment_rad=float(signed),node_error_rad=float(node),
                common_error_rad=float(shared),remainder_rad=float(omitted),
                error_rad=float(node+shared+omitted),
                rms_K=float(rms),node_rms_K=float(noise),sensitivity_rad_K=weights.tolist())
