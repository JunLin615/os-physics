"""Equilibrate transverse stop traction outside a partial guide."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

from ._guide_ritz import basis
from ._guide_stress import _cells, elastic, metric
from .stop_guide import _pressure_ranges, _summary


def _lift(p, x, y, z, t, L, W):
    """Lift (1-y²) t_j on z cell j. Coordinates x,y,z on [-1,1].

    t has zero sum along z. z are local Gauss points within each cell.
    """
    n = len(t)
    h = W/n
    r = h*(z+1)/2
    prefix = h*np.r_[0., np.cumsum(t[:-1])]
    primitive = prefix[:,None]+t[:,None]*r
    # Integral of the primitive from here to the upper face.
    whole = h*(prefix+h*t/2)
    back = np.cumsum(whole[::-1])[::-1,None]-r*(prefix[:,None]+t[:,None]*r/2)
    v = (1+x)/2
    a = v**p
    da = p/L*v**(p-1)
    ia = L/(p+1)*(1-v**(p+1))
    b = 1-y*y
    db = -4*y/W

    def product(f,g,k):
        return f[:,None,None,None]*g[None,:,None,None]*k
    output = np.zeros((6,len(x),len(y),n,len(z)))
    output[0] = product(ia,db,t[:,None])
    output[3] = product(a,b,t[:,None])
    output[5] = -product(da,b,primitive)
    output[2] = -product(da,db,back)
    return output


def transfer(p, model, guide, outer, load, H, u, slip, active, missing, centered, variance,
             inside, field, x, scale, remainder, backing):
    """Fit a nonnegative shear transfer multiplier at each knot."""
    from .guide_strip import _spring, _backing, _offsets

    W,L,K,E = model.width,model.length,model.stiffness,model.modulus
    n = len(inside)
    h = W/n
    w = leggauss(len(x))[1]/2
    avg = _cells(x,n)
    back = avg.T/(n*w[:,None])
    bubble = 1-x*x
    cell = avg @ bubble
    mean = w @ bubble
    square = w @ bubble**2
    phi = basis(x,p)[0]
    # Integrate each z piece exactly, including cross terms with the
    # global stress space. y is global except for the old pixel pressure.
    z = ((2*np.arange(n)[:,None]+1+x)/n-1).ravel()
    interp = legvander(z,len(x)-1) @ np.linalg.inv(legvander(x,len(x)-1))
    wz = np.tile(w/n,n)
    project = interp.T*wz/w[:,None]
    traction = load/W**2*np.outer(1+x,1+x)
    zz = W*((np.arange(n)+.5)/n-.5)
    spring = _spring(p,model,guide,outer)
    cover = W**2*(outer[1]-outer[0])/2
    q = K*np.maximum(active,0.)
    slack = K*np.maximum(-active,0.)
    smooth = basis(leggauss(p+1)[0],p)[0]
    transform = phi @ np.linalg.inv(smooth)
    # Mean over z cells only, preserving the polynomial in y.
    penetration = transform @ field @ (avg @ transform).T
    slip_mean = phi @ slip @ (avg @ phi).T
    area = W*h*w[:,None]
    dx = scale.reshape(6,len(x),len(x),-1)[...,:1]/np.sqrt(w[0])
    fractions, bulk, guide_cost, energy, increment = [],[],[],[],[]
    for i,coeff in enumerate(u):
        # Orthogonal fit to rejected positive penetration.
        amplitude = K*(cell @ missing[i])/(n*square)
        balance = inside*(amplitude.sum()/inside.sum())
        t = model.ny*(balance-amplitude)
        stress = _lift(p,x,x,x,t,L,W)
        stress[0] -= model.nx*bubble[None,:,None,None]*amplitude[:,None]
        stress = stress.reshape(6,len(x),len(x),-1)
        projected = stress @ project.T
        diff = stress-projected @ interp.T
        change = remainder((scale*metric(projected.reshape(scale.shape),model.nu)).ravel())
        tail = (dx*metric(diff,model.nu)*np.sqrt(wz)).ravel()

        old = back @ q[i]
        residual = elastic(x,p,coeff,model)
        residual[0] -= np.tile((traction-model.nx*old @ back.T).ravel(),len(x))
        defect = remainder((scale*metric(residual,model.nu)).ravel())
        diff0 = np.zeros_like(stress)
        diff0[0] = model.nx*(np.repeat(old,len(x),axis=1)-old @ back.T @ interp.T)
        tail0 = (dx*metric(diff0,model.nu)*np.sqrt(wz)).ravel()
        # Orthogonal y remainder of the original pixel pressure.
        local = interp @ old-np.repeat(q[i],len(x),axis=0)
        other = model.nx**2*L/E*W*h*np.sum(wz[:,None]*local**2)

        s = slip[i].ravel()
        ss = s @ spring @ s/guide
        rr = h*h*np.sum((model.ny*q[i])**2)
        sr = h*h*np.sum(model.ny*q[i]*(avg @ slip_mean[i]))
        reaction = model.ny*bubble[:,None]*balance
        rr1 = np.sum(area*reaction*model.ny*old)
        rr2 = np.sum(area*reaction**2)
        sr1 = np.sum(area*reaction*slip_mean[i])
        added = bubble[:,None]*amplitude
        qe = np.sum(area*added*(K*penetration[i]+back @ slack[i]))
        qq = np.sum(area*added**2)
        qh = np.sum(area*added*(back @ slack[i]))
        # Minimize nominal squared knot radius on the segment from the
        # original trial to the lifted one. Any fraction is admissible.
        linear = K*(-defect @ change-tail0 @ tail+sr1+rr1/guide)-qe+2*qh
        quadratic = K*(change @ change+tail @ tail+rr2/guide)+qq
        f = np.clip(-linear/quadratic,0.,1.) if quadratic>0 else 0.
        fractions.append(f)
        bulk.append(np.linalg.norm(defect-f*change)**2+np.linalg.norm(tail0-f*tail)**2+other)
        guide_cost.append(_backing(ss,rr+2*f*rr1+f*f*rr2,sr+f*sr1,cover,guide,backing or {}))
        energy.append(max(0.,K*K*variance[i]-2*f*qe+f*f*qq))
        increment.append(f*amplitude)

    added = np.array(increment)
    moment = np.column_stack((added.sum(axis=1),np.zeros(len(u)),added @ zz))
    values,r2 = _pressure_ranges(active[None],(centered+.5*W*h*mean*moment)[None],
                                (np.array(bulk)+guide_cost)[None],(np.array(energy)/K**2)[None],W,K,None)
    # Slack is pixelwise constant. Account for all mixed products of
    # the added pressure and slack along each squared-time chord.
    m = .5-1/(6*(2*np.arange(len(u)-1)+1))
    cross = 1/6-1/(30*(2*np.arange(len(u)-1)+1)**2)
    weighted = h*h*(cell @ slack)
    r2 += np.sum((1-m-cross)[:,None]*added[:-1]*weighted[:-1]
                 +cross[:,None]*(added[:-1]*weighted[1:]+added[1:]*weighted[:-1])
                 +(m-cross)[:,None]*added[1:]*weighted[1:],axis=1)
    radius = 2*H*np.sqrt(r2).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    report = _summary(2*H*values,radius,W)
    _offsets(report,2*H*values,radius,W)
    return dict(fractions=np.array(fractions).tolist(),max_bulk_J=float(max(bulk)),
                max_guide_J=float(max(guide_cost)),**report)
