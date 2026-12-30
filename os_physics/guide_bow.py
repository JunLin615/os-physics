"""Complementary-work bounds on the thermal bow of a supported square."""
from itertools import product

import numpy as np
from numpy.polynomial import legendre
from scipy.linalg import lstsq

from ._guide_stress import _line, metric, tensor
from .stop_guide import _number
from .stop_motion import _table


def _modes(x,p,h):
    """Legendre columns, derivatives and integrals to the right endpoint."""
    eye = np.eye(p+1)
    v = legendre.legvander(x,p+1)
    primitive = legendre.legint(eye)
    return (v[:,:-1], (2/h)*(v[:,:-2] @ legendre.legder(eye)),
            (h/2)*(primitive.sum(axis=0)-v @ primitive))


def _static(x,p,h,shear):
    # Use in-plane reflection parity. Odd shear bubbles vanish on both
    # sides and have zero integral, allowing free lateral tractions.
    b,db,ib = [v[:,3::2] for v in _line(x,1.,p)]
    a = _modes(x,p,1.)[0][:,::2]
    z = _modes(x,p,h)[0]
    v,dv,iv = _line(x,h,p)
    for m,length in ((v,1.),(dv,0.),(iv,h*(1-x)/2)):
        m[:,0] = length-m[:,1]
    keep = np.r_[shear>0,np.ones(p-1,dtype=bool)]
    v,dv,iv = [m[:,keep] for m in (v,dv,iv)]

    def block(entries):
        first = next(iter(entries.values()))
        return np.stack([entries.get(k,np.zeros_like(first)) for k in range(6)])
    yield block({0:tensor(ib,db,z),1:tensor(db,ib,z),3:tensor(b,b,z)})
    yield block({0:tensor(ib,a,dv),2:tensor(db,a,iv),4:tensor(b,a,v)})
    yield block({1:tensor(a,ib,dv),2:tensor(a,db,iv),5:tensor(a,b,v)})
    yield block({2:tensor(a,a,z[:,:1])})


def _kinematic(x,p,h):
    """Generate symmetric strains and displacements, no rigid rotations."""
    a,b = _modes(x,p,1.)[:2]
    z,dz = _modes(x,p,h)[:2]
    for i in range(3):
        shapes = [(a[:,int(i==k)::2],b[:,int(i==k)::2]) for k in range(2)]+[(z,dz)]
        value = tensor(*(v[0] for v in shapes))
        u = np.zeros((3,*value.shape))
        strain = np.zeros((6,*value.shape))
        u[i] = value
        for j in range(3):
            deriv = tensor(*(v[int(k==j)] for k,v in enumerate(shapes)))
            if j==i:
                strain[i] = deriv
            else:
                strain[2+i+j] = deriv/2
        yield strain,u


def _project(matrix,rhs):
    matrix /= np.linalg.norm(matrix,axis=0)
    coef,_,rank,_ = lstsq(matrix,rhs,lapack_driver="gelsy")
    if rank!=matrix.shape[1]:
        raise ArithmeticError("rank loss in polynomial bow basis")
    return matrix @ coef


def _fields(p,h,nu,normal,shear,thermal,free=None,patches=None):
    x,w = legendre.leggauss(p+2)
    n = len(x)
    w /= 2
    scale = np.sqrt(np.outer([1,1,1,2,2,2],h*tensor(w,w,w)))[:,:,None]
    face = np.sqrt(tensor(w,w))
    trace = legendre.legvander([-1.,1.],p+1) @ np.linalg.inv(legendre.legvander(x,p+1))
    springs = np.sqrt(np.stack([shear,shear,normal]))[:,:,None,None]

    def ends(values):
        a = values.reshape(3,n*n,n,-1)
        return np.einsum("ij,kljm->kilm",trace,a)*face[None,None,:,None]

    def vector(volume,surface):
        return np.vstack([v.reshape(-1,v.shape[-1]) for v in (volume,surface)])

    # Both right sides are represented by work against compatible modes.
    thermal = np.atleast_2d(thermal)
    columns = len(thermal)+1
    eigen = np.zeros((6,n**3,columns))
    for col,(low,high) in enumerate(thermal):
        eigen[:3,:,col] = np.tile(low+(high-low)*(x+1)/2,n*n)
    traction = np.zeros((3,2,n*n,columns))
    traction[2,1,:,-1] = -30*np.repeat((3*x*x-1)/2,n)
    rhs = vector(scale*metric(eigen,nu,inverse=True),face[None,None,:,None]*traction/
                 np.where(springs>0,springs,1.))
    if patches is not None:
        from ._bow_patches import columns as patch_columns
        stress,tail = patch_columns(x,w,h,nu,patches)
        rhs[:,-1] = 0.
        rhs[:len(stress),-1] = stress[:,0]
    modes = np.hstack([vector(scale*metric(e,nu,inverse=True),springs*ends(u))
                       for e,u in _kinematic(x,p,h)])
    trial = _project(modes,rhs)
    del modes

    def equilibrium(stress):
        # Foundation reactions in the generalized stress oppose sigma.n.
        reaction = ends(stress[[4,5,2]])*np.array([1.,-1.])[None,:,None,None]
        if free is not None:
            reaction[:2,free] = 0.
        return vector(scale*metric(stress,nu),
                      np.divide(reaction,springs,out=np.zeros_like(reaction),where=springs>0))
    constrained = shear if free is None else np.where(free,0.,shear)
    static = np.hstack([equilibrium(s) for s in _static(x,p,h,constrained)])
    if patches is not None:
        # Keep surface rows last for the variable support calculation.
        extra = np.zeros((len(tail),columns))
        extra[:,-1] = tail[:,0]
        rhs = np.vstack([extra,rhs])
        trial = np.vstack([np.zeros_like(extra),trial])
        static = np.vstack([np.zeros((len(tail),static.shape[1])),static])
        lift = np.zeros((len(rhs),len(tail)-1))
        lift[:len(tail)] = tail[:,1:]
        lift[len(tail):len(tail)+len(stress)] = stress[:,1:]
        static = np.hstack([static,lift])
    defect = rhs+_project(static,trial-rhs)-trial
    return rhs,trial,defect


def solve(width_m,thickness_m,E_Pa,nu,alpha_per_K,delta_K,normal_N_m3,tangent_N_m3,*,
          degree=4,uncertainty=None,patches_m=None,history=None,switch=None):
    """Bound static bow and optionally simulate a tangential spring switch."""
    if switch is not None and (history is not None or uncertainty is not None):
        raise ValueError("switch requires a nominal case without history or uncertainty")
    if not all(_number(v) and v>0 for v in (width_m,thickness_m,E_Pa)):
        raise ValueError("positive width, thickness and Young modulus required")
    if not _number(nu) or not -1<nu<.5 or not _number(alpha_per_K):
        raise ValueError("isotropic stable Poisson ratio and finite CTE required")
    if type(degree) is not int or degree<3:
        raise ValueError("integer degree at least three required")
    normal = _table(normal_N_m3,(2,),"normal_N_m3")
    if np.any(normal<=0):
        raise ValueError("positive normal springs on both faces required")
    shear = _table(tangent_N_m3,(2,),"tangent_N_m3",True)
    thermal = alpha_per_K*_table(delta_K,(2,),"delta_K")
    scale = width_m/E_Pa
    patches = None
    if patches_m is not None:
        from ._bow_patches import geometry
        patches = geometry(patches_m,width_m)
    extra = {}
    if history is not None:
        if uncertainty is not None:
            raise ValueError("use history.supports instead of uncertainty")
        if not isinstance(history,dict):
            raise ValueError("invalid history")
        if not {"supports","support_schedule"} & set(history):
            thermal = np.vstack([thermal,alpha_per_K*np.eye(2)])
    rhs,u,r = _fields(degree,thickness_m/width_m,nu,normal*scale,shear*scale,thermal,patches=patches)
    if history is not None:
        from ._bow_history import expose, grids, _schedule
        patterns = grids(history)

        def system(normal,shear,spec,fields=None):
            if not isinstance(spec,dict) or set(spec)-{"normal_N_m3","tangent_N_m3","spatial"}:
                raise ValueError("invalid history supports")
            spatial = spec.get("spatial",False)
            if type(spatial) is not bool:
                raise ValueError("spatial must be boolean")
            tangent,free,intervals = _supports(spec,normal,shear)
            if fields is None:
                fields = _fields(degree,thickness_m/width_m,nu,normal*scale,tangent*scale,
                                 alpha_per_K*np.eye(2),free=free,patches=patches)
            budgets = []
            if patterns:
                from ._bow_grid import transfer
                sensor = _sensor(degree,thickness_m/width_m,nu,alpha_per_K,fields,intervals,spatial)
                budgets = [transfer(g,(width_m,width_m,thickness_m),*sensor) for g in patterns]
            return fields,budgets,intervals,spatial

        schedule = None
        if "support_schedule" in history:
            if "supports" in history:
                raise ValueError("use supports or support_schedule")
            schedule = _schedule(history["support_schedule"],history.get("times_s"))
            systems = []
            for state in history["support_schedule"]["states"]:
                if not isinstance(state,dict) or set(state)-{"normal_N_m3","tangent_N_m3","supports"}:
                    raise ValueError("invalid support state")
                k = _table(state.get("normal_N_m3",normal),(2,),"normal_N_m3")
                g = _table(state.get("tangent_N_m3",shear),(2,),"tangent_N_m3",True)
                systems.append(system(k,g,state.get("supports",{})))
        elif "supports" in history:
            systems = [system(normal,shear,history["supports"])]
        else:
            fields = tuple(v[:,1:] for v in (rhs,u,r))
            rhs,u,r = (v[:,[0,-1]] for v in (rhs,u,r))
            systems = [system(normal,shear,{},fields)]
        extra["history"] = expose(history,systems,patterns,degree+2,schedule)
    direct = rhs[:,1] @ u[:,0]
    center = direct+(rhs[:,0]-u[:,0]) @ u[:,1]+.5*(r[:,0] @ r[:,1])
    gaps = np.linalg.norm(r,axis=0)
    radius = .5*gaps[0]*gaps[1]
    if switch is not None:
        from ._bow_switch import response
        case = dict(width_m=width_m, thickness_m=thickness_m, E_Pa=E_Pa, nu=nu,
                    alpha_per_K=alpha_per_K, delta_K=delta_K, normal_N_m3=normal,
                    tangent_N_m3=shear, degree=degree, patches_m=patches_m)
        extra["switch"] = response(case, patches, switch)
    if patches is not None:
        extra["patches_m"] = list(patches_m)
    if uncertainty is not None:
        extra["uncertainty"] = _range(uncertainty,degree,thickness_m/width_m,nu,scale,
                                      alpha_per_K,delta_K,normal,shear,patches,
                                      (width_m,width_m,thickness_m))
    return dict(**extra,degree=degree,trial_rad=float(direct),center_rad=float(center),
                radius_rad=float(radius),bow_rad=[float(center-radius),float(center+radius)],
                thermal_gap_J=float(gaps[0]**2*E_Pa*width_m**3),
                observation_gap_per_J=float(gaps[1]**2/(E_Pa*width_m**3)))


def _excess(x,z,lo,hi,spatial):
    """Upper bound added spring terms relative to unit stiffness ratio."""
    xx = np.sum(x*x)
    if lo==0.:
        # Static reaction was constrained to zero for this entire face.
        return (hi-1)*xx
    zz = np.sum(z*z)
    a = (lo-1)*xx+(1/lo-1)*zz
    b = (hi-1)*xx+(1/hi-1)*zz
    if not spatial or lo==hi:
        return max(a,b)
    scaled = z/np.sqrt(lo*hi)
    product_bound = np.linalg.norm(x-scaled)*np.linalg.norm(x+scaled)
    simple = (hi-1)*xx+(1/lo-1)*zz
    return min(simple,(a+b+(hi-lo)*product_bound)/2)


def _envelope(rhs,u,r,n,intervals,spatial):
    """Use one Young scale for both volume and all supports."""
    if not np.any(rhs[:,0]):
        return [0.,0.]
    center = rhs[:,1] @ u[:,0]+(rhs[:,0]-u[:,0]) @ u[:,1]+.5*(r[:,0] @ r[:,1])
    gaps = np.linalg.norm(r,axis=0)
    x = u[-6*n*n:].reshape(3,2,-1,2)
    z = x+r[-6*n*n:].reshape(x.shape)
    terms = []
    for sl,side,lo,hi in intervals:
        terms.append((x[sl,side],z[sl,side],lo,hi))
    # Any positive multiplier suffices. Include the best nominal one.
    ref = np.sqrt(gaps[1]/gaps[0]) if min(gaps)>0 else 1.
    result = []
    for sign in (-1.,1.):
        best = np.inf
        for scale in ref*np.exp2(np.arange(-16,17)/2):
            bound = (scale*gaps[0])**2+(gaps[1]/scale)**2
            for a,b,lo,hi in terms:
                v = scale*a[...,0]-sign*a[...,1]/scale
                t = scale*b[...,0]+sign*b[...,1]/scale
                bound += _excess(v,t,lo,hi,spatial)
            best = min(best,bound)
        result.append(float(center+sign*best/4))
    return result


def _box(spec,key,nominal):
    rows = _table(spec.get(key,np.column_stack([nominal,nominal])),(2,2),key)
    if np.any(rows[:,0]>nominal) or np.any(rows[:,1]<nominal):
        raise ValueError(f"{key} intervals must contain nominal values")
    return rows


def _supports(spec,normal,shear):
    normal_box = _box(spec,"normal_N_m3",normal)
    tangent_box = _box(spec,"tangent_N_m3",shear)
    if np.any(normal_box<=0) or np.any(tangent_box<0):
        raise ValueError("need positive normal and nonnegative tangent stiffnesses")
    # A positive reference retains the slip trial even for a zero lower end.
    tangent = np.where(shear>0,shear,tangent_box[:,1]/2)
    intervals = []
    for sl,ref,values in ((slice(0,2),tangent,tangent_box),(slice(2,3),normal,normal_box)):
        for side,(value,(lo,hi)) in enumerate(zip(ref,values)):
            if lo<hi:
                intervals.append((sl,side,lo/value,hi/value))
    return tangent,tangent_box[:,0]==0.,intervals


def _range(spec,p,h,nu,scale,alpha,delta,normal,shear,patches,size):
    keys = {"normal_N_m3","tangent_N_m3","delta_K","spatial","residual_rms_K","residual_mean_K","residual_grid"}
    if not isinstance(spec,dict) or not spec or set(spec)-keys:
        raise ValueError("uncertainty expects spring or temperature intervals and optional spatial")
    spatial = spec.get("spatial",False)
    if type(spatial) is not bool:
        raise ValueError("spatial must be boolean")

    rms = spec.get("residual_rms_K",0.)
    mean = spec.get("residual_mean_K",rms)
    if ("residual_mean_K" in spec and "residual_rms_K" not in spec
            or not all(_number(v) and v>=0 for v in (mean,rms))):
        raise ValueError("need nonnegative residual_rms_K and optional residual_mean_K")

    temperatures = _box(spec,"delta_K",delta)
    tangent,free,intervals = _supports(spec,normal,shear)
    corners = np.unique(list(product(*temperatures)),axis=0)
    fields = _fields(p,h,nu,normal*scale,tangent*scale,alpha*corners,free=free,patches=patches)
    results = [_envelope(*(a[:,[i,-1]] for a in fields),p+2,intervals,spatial)
               for i in range(len(corners))]
    extra = {}
    error = shift = 0.
    if "residual_rms_K" in spec or "residual_grid" in spec:
        sphere,tail,reflection,gain = _sensor(p,h,nu,alpha,fields,intervals,spatial)
        if "residual_rms_K" in spec:
            budget = _rms_gain(sphere,tail,reflection,abs(gain),rms,mean)
            extra["temperature_residual"] = budget
            error += budget["error_rad"]
        if "residual_grid" in spec:
            from ._bow_grid import transfer
            grid = transfer(spec["residual_grid"],size,sphere,tail,reflection,gain)
            extra["residual_grid"] = grid
            shift = grid["increment_rad"]
            error += grid["error_rad"]
    return dict(**extra,bow_rad=[min(row[0] for row in results)+shift-error,
                                 max(row[1] for row in results)+shift+error],
                spatial=spatial,delta_K=corners.tolist(),corner_bow_rad=results)


def _sensor(p,h,nu,alpha,fields,intervals,spatial):
    """Thermal response from the reciprocal sensor problem."""
    _,trial,residual = fields
    n = p+2
    u,r = trial[:,-1],residual[:,-1]
    x = u[-6*n*n:].reshape(3,2,-1)
    z = x+r[-6*n*n:].reshape(x.shape)
    gap2 = r @ r
    # Integrating arbitrary local spring maxima also covers the case
    # of a constant uncertain spring. Retain the requested distinction.
    for sl,side,lo,hi in intervals:
        gap2 += _excess(x[sl,side],z[sl,side],lo,hi,spatial)

    # The unknown exact generalized strain is u+r/2 plus a reflection
    # of r/2. Only its spherical volume component does thermal work.
    start = len(u)-6*n*n-6*n**3
    c = (u+.5*r)[:-6*n*n]
    sphere = c[start:].reshape(6,-1)[:3].sum(axis=0)/np.sqrt(3)
    return (sphere.reshape(n,n,n),np.linalg.norm(c[:start]),.5*np.sqrt(gap2),
            alpha*np.sqrt(3*h/(1-2*nu)))


def _rms_gain(sphere,tail,reflection,scale,rms,mean):
    w = legendre.leggauss(len(sphere))[1]/2
    sphere = sphere.ravel()
    unit = np.sqrt(tensor(w,w,w))
    constant = unit @ sphere
    oscillation = np.hypot(np.linalg.norm(sphere-constant*unit),tail)
    return _temperature_budget(constant,oscillation,reflection,scale,rms,mean)


def _temperature_budget(constant,oscillation,radius,scale,rms,mean):
    length = np.hypot(constant,oscillation)
    optimum = min(mean,rms*abs(constant)/length) if length else 0.
    other = np.sqrt(max(0.,(rms-optimum)*(rms+optimum)))
    bound = abs(constant)*optimum+oscillation*other+rms*radius
    return dict(mean_rad_K=float(scale*abs(constant)),
                fluctuation_rad_K=float(scale*oscillation),
                remainder_rad_K=float(scale*radius),error_rad=float(scale*bound))
