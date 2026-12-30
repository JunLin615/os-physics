"""Insulated orthotropic heat diffusion on a square guide cross section."""
from mpmath import mp
import numpy as np

from .guide_slab import _decay, projection
from .stop_guide import _model, _number
from .stop_guide_path import solve as contact
from .stop_motion import _table


def _axis(ctx, coords, width, count):
    """Linear interpolant mass matrix and orthonormal cosine moments."""
    z = np.asarray(coords)
    if z.ndim != 1 or len(z)<2:
        raise ValueError("at least two knots per direction required")
    z = _table(z,z.shape,"section coordinates")
    if z[0] != 0 or z[-1] != width or not np.all(np.diff(z)>0):
        raise ValueError("increasing section coordinates from 0 to width_m required")
    x = [ctx.mpf(float(v))/float(width) for v in z]
    gram = ctx.matrix(len(x))
    coeff = ctx.matrix(count+1,len(x))
    for i,(a,b) in enumerate(zip(x,x[1:])):
        h = b-a
        for j in (i,i+1):
            gram[j,j] += h/3
            coeff[0,j] += h/2
        gram[i,i+1] = gram[i+1,i] = h/6
        for n in range(1,count+1):
            # Integral of a linear hat times sqrt(2) cos(n pi x).
            k = n*ctx.pi
            value = (ctx.cospi(n*a)-ctx.cospi(n*b))/(h*k)
            coeff[n,i] += ctx.sqrt(2)*(value-ctx.sinpi(n*a))/k
            coeff[n,i+1] += ctx.sqrt(2)*(ctx.sinpi(n*b)-value)/k
    return gram,coeff


def spectrum(width_m, y_m, z_m, delta_K, modes):
    """Return ordinary cosine amplitudes including the mean and three tail RMSs."""
    if not _number(width_m) or width_m <= 0:
        raise ValueError("positive width_m required")
    if (not isinstance(modes,(list,tuple)) or len(modes)!=2
            or not all(type(n) is int and n>0 for n in modes)):
        raise ValueError("two positive mode counts required")
    ctx = mp.clone()
    ctx.dps = 50
    my,cy = _axis(ctx,y_m,width_m,modes[0])
    mz,cz = _axis(ctx,z_m,width_m,modes[1])
    t = ctx.matrix(_table(delta_K,(my.rows,mz.rows),"delta_K").tolist())
    # Remove a constant before computing the tails. Constant fields
    # have exactly zero residual, even for a large mean temperature.
    base = t[0,0]
    t = t-ctx.ones(t.rows,t.cols)*base
    coeff = cy*t*cz.T
    coeff[0,0] += base
    for i in range(coeff.rows):
        for j in range(coeff.cols):
            coeff[i,j] *= ctx.sqrt(2)**(int(i>0)+int(j>0))
    py,pz = cy.T*cy,cz.T*cz
    ey,ez = my-py,mz-pz

    def rms(a,b):
        # Tail matrices annihilate constants. Difference explicitly along
        # omitted axes so additive fields have exactly zero mixed tail.
        residual = t.copy()
        if a is ey:
            residual -= ctx.ones(t.rows,1)*residual[0,:]
        if b is ez:
            residual -= residual[:,0]*ctx.ones(1,t.cols)
        gram = residual.T*a*residual*b
        value = sum(gram[i,i] for i in range(gram.rows))
        if value < 0:
            raise ArithmeticError("negative omitted-mode energy")
        return float(ctx.sqrt(value))

    tails = [rms(ey,pz),rms(py,ez),rms(ey,ez)]
    return dict(cosine_K=np.asarray(coeff.tolist(),float).tolist(),initial_tail_rms_K=tails)


def thermal(width_m,times_s,diffusivity_m2_s,axial_cte_per_K,initial_section):
    """RMS error against the joint affine-in-section and linear-in-time field."""
    if not isinstance(initial_section,dict) or set(initial_section)!={"y_m","z_m","delta_K","modes"}:
        raise ValueError("initial_section needs y_m, z_m, delta_K and modes")
    data = spectrum(width_m,**initial_section)
    c = np.asarray(data["cosine_K"])
    diffusivity = _table(diffusivity_m2_s,(2,),"diffusivity_m2_s")
    if min(diffusivity)<=0:
        raise ValueError("positive diffusivity in both directions required")
    projections = [projection(width_m,times_s,float(d),axial_cte_per_K,row,joint=True)
                   for d,row in zip(diffusivity,(c[1:,0],c[0,1:]))]
    t = np.asarray(times_s,float)
    rates = diffusivity*(np.pi/width_m)**2
    y,z = [r*np.arange(1,n)**2 for r,n in zip(rates,c.shape)]
    mixed = y[:,None]+z
    # Retained mixed modes project to zero on both affine gradients.
    # Their full error and all three omitted blocks are orthogonal to
    # each other. Omitted pure modes need not be orthogonal to a ramp.
    mixed_rms = np.zeros(len(t)-1)
    for rate,value in zip(mixed.flat,c[1:,1:].flat):
        mixed_rms = np.hypot(mixed_rms, value*_decay(rate,t)/2)
    slow = rates*np.asarray(c.shape)**2
    omitted = np.array([v*_decay(r,t) for v,r in
                        zip(data["initial_tail_rms_K"],(*slow,slow.sum()))])
    tails = abs(axial_cte_per_K)*np.hypot.reduce(omitted,axis=0)
    ramps = np.hypot.reduce([row["joint_rms"] for row in projections],axis=0)
    mixed_rms *= abs(axial_cte_per_K)
    errors = np.hypot(ramps+tails,mixed_rms)
    gradient = np.array([row["axial_gradient_z_per_m"] for row in projections]).T
    return dict(**data,axial_strain_gradient_per_m=gradient.tolist(),
                ramp_rms=ramps.tolist(),tail_rms=tails.tolist(),mixed_rms=mixed_rms.tolist(),
                axial_strain_error_rms=errors.tolist())


def solve(length_m,width_m,E_Pa,stiffness_N_m3,normal,times_s,load_N,skew_m,free_m,
          diffusivity_m2_s,axial_cte_per_K,initial_section,*,nu=0.,elastic_range=None,
          stiffness_range_N_m3=None,degree=4,pixels=32,panels=8,guide_min_N_m3=None):
    """Bilinear initial section, constant diffusion axes y,z and axial CTE."""
    model,_ = _model(length_m,width_m,E_Pa,stiffness_N_m3,normal,nu,
                     elastic_range,stiffness_range_N_m3,guide_min_N_m3)
    data = thermal(width_m,times_s,diffusivity_m2_s,axial_cte_per_K,initial_section)
    motion = model.nx*length_m*axial_cte_per_K*data["cosine_K"][0][0]
    free = _table(free_m,(len(times_s),),"free_m")+motion
    history = dict(load_N=load_N,skew_m=skew_m,free_m=free,
                   axial_strain_gradient_per_m=data["axial_strain_gradient_per_m"])
    out = contact(length_m,width_m,E_Pa,stiffness_N_m3,normal,times_s,[history],
                  nu=nu,elastic_range=elastic_range,stiffness_range_N_m3=stiffness_range_N_m3,
                  degree=degree,pixels=pixels,panels=panels,guide_min_N_m3=guide_min_N_m3,
                  axial_strain_error_rms=data["axial_strain_error_rms"])
    return dict(**out,thermal=dict(**data,mean_motion_m=motion))
