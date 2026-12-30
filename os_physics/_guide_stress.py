"""Statically admissible shear corrections for the synthetic guide coupon."""
from dataclasses import replace
from functools import reduce
from fractions import Fraction

import numpy as np
from numpy.polynomial import legendre
from scipy.linalg import qr, solve_triangular

from ._guide_ritz import responses, basis


def tensor(*args):
    return reduce(np.kron, args)


def _line(x, h, p):
    """Boundary-adapted values, slopes and integrals to the right endpoint."""
    coeff = np.eye(p+1)
    for j in range(2, p+1):
        coeff[j-2, j] = -1.
    coeff[:, 1] = 0.
    coeff[:2, 1] = .5
    v = legendre.legvander(x, p+1)
    primitive = legendre.legint(coeff)
    result = (v[:, :-1] @ coeff, 2/h*(v[:, :-2] @ legendre.legder(coeff)),
              h/2*(primitive.sum(axis=0)-v @ primitive))
    return result


def _shears(x, p, L, W, *, free_end=False):
    """Columns in order xx, yy, zz, xy, xz, yz. Each is self-equilibrated."""
    a, da, ia = _line(x, L, p)
    b, db, ib = _line(x, W, p)
    c, dc, ic = b, db, ib
    # Every shear vanishes on the free boundaries that constrain it.
    # Integrate the negative divergence along each diagonal direction.
    def block(items):
        exemplar = next(iter(items.values()))
        return np.stack([items.get(i, np.zeros_like(exemplar)) for i in range(6)])

    # For a free tangential trace also require zero xy at x=L.
    first = 2 if free_end else 1
    # xy and yz must give zero net divergence integrated over y.
    # First take independent zero-y-mean modes.
    # P_j - P_{j-2} has zero mean for j >= 3.
    yield block({3: tensor(a[:, first:], b[:, 3:], c),
                 0: tensor(ia[:, first:], db[:, 3:], c),
                 1: tensor(da[:, first:], ib[:, 3:], c)})
    yield block({5: tensor(a, b[:, 3:], c[:, 2:]),
                 1: tensor(a, ib[:, 3:], dc[:, 2:]),
                 2: tensor(a, db[:, 3:], ic[:, 2:])})
    yield block({4: tensor(a[:, 2:], b, c[:, 2:]),
                 0: tensor(ia[:, 2:], b, dc[:, 2:]),
                 2: tensor(da[:, 2:], b, ic[:, 2:])})
    # Nonzero mean from a common stream function. Its mixed derivatives
    # cancel in y equilibrium, so no yy correction is necessary.
    yield block({3: tensor(a[:, first:], b[:, 2:3], dc[:, 2:]),
                 5: -tensor(da[:, first:], b[:, 2:3], c[:, 2:]),
                 0: tensor(ia[:, first:], db[:, 2:3], dc[:, 2:]),
                 2: -tensor(da[:, first:], db[:, 2:3], ic[:, 2:])})


def metric(stress, nu, *, inverse=False):
    """Square root of E times isotropic compliance in the symmetric tensor norm."""
    if nu == 0:
        return stress
    dev = np.sqrt(1+nu)
    sphere = np.sqrt(1-2*nu)
    if inverse:
        dev, sphere = 1/dev, 1/sphere
    transformed = dev*stress
    transformed[:3] += (sphere-dev)*stress[:3].mean(axis=0)
    return transformed


def space(p, model, *, free_end=False):
    L, W, E = model.length, model.width, model.modulus
    x, w = legendre.leggauss(p+2)
    weights = tensor(w, w, w)*L*W**2/8
    scale = np.sqrt(np.outer([1, 1, 1, 2, 2, 2], weights)/E)
    modes = np.concatenate(list(_shears(x, p, L, W, free_end=free_end)), axis=2)
    stress = (metric(modes, model.nu)*scale[:, :, None]).reshape(scale.size, -1)
    stress /= np.linalg.norm(stress, axis=0)
    q, r = np.linalg.qr(stress, mode="reduced")

    def remainder(values):
        # Use the actual admissible basis, even if QR loses orthogonality.
        coefficients = solve_triangular(r, q.T @ values)
        return values-stress @ coefficients
    return x, scale, remainder


def _strain(x, p, u, model):
    L, W = model.length, model.width
    phi, grad = basis(x, p)
    grad_u = [tensor(*(2/h*grad if i == j else phi for j, h in enumerate((L, W, W)))) @ u.T
              for i in range(3)]
    return np.stack([grad_u[i][:, i] for i in range(3)]+[
        .5*(grad_u[i][:, j]+grad_u[j][:, i]) for i, j in ((0, 1), (0, 2), (1, 2))])


def _stress(strain, model):
    stress = (2*model.shear)*strain
    stress[:3] += model.lame_first*strain[:3].sum(axis=0)
    return stress


def elastic(x, p, u, model):
    return _stress(_strain(x, p, u, model), model)


def trials(p, skew_m, load_N, times, gap_m, model, order=24, detach_last=True):
    coeff, ids = responses(p, skew_m, model, volume=True)
    free = model.peak-gap_m-model.fall*times**2
    return _iterate(p, model, coeff[:, :1], coeff[:, 1:], ids, load_N, free, skew_m,
                    model.gy, model.gz, order, detach_last)


def path_trials(p, model, states):
    """Use linearity to impose two variable supports at all saved states."""
    load, free, skew, gy, gz = states.T
    coeff, ids = responses(p, 1., model, volume=True)
    imposed = coeff[:, :1]*skew
    if np.any(gz):
        bottom, _ = responses(p, 0., replace(model, gz=1.), volume=True)
        imposed += bottom[:, :1]*gz
    return _iterate(p, model, imposed, coeff[:, 1:], ids, load, free, skew, gy, gz, 24, False)


def _iterate(p, model, imposed, response, ids, load, free, skew, gy, gz, order, detach_last):
    W, K = model.width, model.stiffness
    x, w = legendre.leggauss(max(order, p+1))
    phi = basis(x, p)[0]
    trace = tensor(phi, phi)
    y, z = np.meshgrid((x+1)/2, (x+1)/2, indexing='ij')
    traction = 4/W**2*(y*z).ravel()
    weighted = trace.T*(tensor(w, w)*W**2/4)
    rhs = (weighted @ traction)[:, None]*load
    pressure = np.zeros((len(traction), len(free)))
    y, z = y.reshape(-1, 1)-.5, z.reshape(-1, 1)-.5
    rising = free+model.ny*skew*z+model.nx*model.length*W*(gy*y+gz*z)
    # Only trial quality depends on convergence. Relax stiff cases
    # using the trace compliance upper bound in the discrete face norm.
    rho = model.nx**2*K*model.length/model.modulus
    step = min(1., 1.5/(1.+rho))
    for _ in range(40):
        actions = rhs-model.nx*(weighted @ pressure)
        end = imposed[ids]+response[ids] @ actions
        target = K*(rising+model.nx*(trace @ end))
        pressure = np.maximum(0., pressure+step*(target-pressure))
    if detach_last:
        actions[:, -1] = rhs[:, -1]  # detached trial on both tails
    u = imposed+response @ actions
    return u.T.reshape(len(free), 3, -1), u[ids].T


def _cells(x, count):
    """Gauss-grid polynomial to pixel means. Its weighted adjoint projects back."""
    v = legendre.legvander(x, len(x)-1)
    primitive = legendre.legint(np.linalg.inv(v))
    limits = np.linspace(-1., 1., count+1)
    matrix = legendre.legvander(limits, len(x)) @ primitive
    return np.diff(matrix, axis=0)*count/2


def _pixel_energy(x,w,avg,width):
    """Integrate squared residuals directly for polynomial and pixel fields.

    w integrates the mean on [-1,1]. Both closures accept leading batch axes.
    """
    count = len(avg)
    local = (2*np.arange(count)[:,None]+1+x)/count-1
    transform = np.linalg.inv(legendre.legvander(x,len(x)-1))
    evaluate = legendre.legvander(local,len(x)-1) @ transform
    difference = (evaluate-avg[:,None,:])*np.sqrt(w/count)[None,:,None]
    # Preserve the full norm, without truncating any small diagonal.
    root = qr(difference.reshape(-1,len(x)),mode="economic")[1]
    back = avg.T/(count*w[:,None])

    def variance(field):
        # I-Py Pz = (I-Py) + Py(I-Pz), with orthogonal summands.
        centered = field-field[...,:1,:1]
        first = (root @ centered)*np.sqrt(w)
        second = (avg @ centered @ root.T)/np.sqrt(count)
        return width**2*(np.sum(first**2,axis=(-2,-1))+np.sum(second**2,axis=(-2,-1)))

    def tail(pressure):
        # Split the pressure projection error into its pixel mean and
        # the within-pixel variation of the polynomial projection.
        jump = pressure-pressure[...,:1,:1]
        projected = back @ jump @ back.T
        error = jump-avg @ projected @ avg.T
        return width**2*np.mean(error**2,axis=(-2,-1))+variance(projected)

    return variance,tail


def _without_translation(coefficients):
    # The first two 1D basis functions sum to one. Subtract a rigid
    # offset before evaluating the tensor polynomial, keeping all bubbles.
    result = coefficients.copy()
    result[...,:2,:2] -= coefficients[...,:1,:1]
    return result


def _first_moments(varying, mean, x, w, avg, W, K):
    """Integrate centered moments of K/2 (d + |pixel mean d|).

    The constant part drops out. Reflect across each midplane before
    averaging so even a sub-ulp gradient survives uniform compression.
    """
    n = mean.shape[-1]
    arm = (2*np.arange(n)+1-n)/n
    area = np.outer(w,w)
    result = []
    for axis, r, t in ((-2,x[:,None],arm[:,None]),(-1,x,arm)):
        odd = (varying-np.flip(varying,axis))/2
        reflection = np.flip(mean,axis)
        # Across a sign change there is no large common offset. Within
        # one branch the absolute value has slope +1 or -1.
        diff = np.where((mean>=0)==(reflection>=0),
                        np.where(mean>=0,1.,-1.)*(avg @ odd @ avg.T),
                        (abs(mean)-abs(reflection))/2)
        smooth = np.sum(area*r*odd,axis=(-2,-1))
        pixel = np.mean(t*diff,axis=(-2,-1))
        result.append(K*W**3/4*(smooth+pixel))
    return result


def snapshot(p, x, scale, remainder, pixels, skew, load, time, u, end, gap, model, materials=()):
    L, W, E, K = model.length, model.width, model.modulus, model.stiffness
    # d is a polynomial, but the trial pressure is constant in each
    # pixel. Retain the projection tail of this discontinuous load.
    w = legendre.leggauss(len(x))[1]/2
    area = np.outer(w, w)*W**2
    phi = basis(x, p)[0]
    # Combine constant terms before adding any spatial variation.
    # Retain represented input products through near-exact cancellation.
    q = lambda value: Fraction(float(value))
    offset = float(q(model.peak)-q(gap)-q(model.fall)*q(time)**2+q(model.nx)*q(end.flat[0]))
    varying = model.nx*phi @ _without_translation(end.reshape(p+1,p+1)) @ phi.T
    varying += .5*model.ny*skew*x[None,:]
    varying += model.free_gradient((1+x[:,None])/2,(1+x[None,:])/2)
    d = offset+varying
    a = _cells(x, pixels)
    back = a.T/(pixels*w[:, None])
    mean = offset+a @ varying @ a.T
    pressure = K*np.maximum(0., mean)
    projection = back @ pressure @ back.T
    pixel_variance,pressure_tail = _pixel_energy(x,w,a,W)
    tail = pressure_tail(pressure)
    traction = load/W**2*np.outer(1+x, 1+x)
    strain = _strain(x, p, u, model)
    trial = _stress(strain, model)
    stress = trial.copy()
    stress[0] -= np.tile((traction-model.nx*projection).ravel(), len(x))
    residual = (scale*metric(stress, model.nu)).ravel()
    defect = remainder(residual)
    # The orthogonal remainder is pure xx, with compliance 1/E at any nu.
    compliance = defect @ defect+model.nx**2*L/E*tail
    if materials or model.guide_min is not None:
        equilibrium = trial-metric(defect.reshape(scale.shape)/scale, model.nu, inverse=True)
    if materials:
        # Freeze both trial fields. For any new tensor C the same static
        # stress S remains admissible. Measure C:strain - S at each
        # material corner, including the omitted pure axial component.
        compliance = 0.
        for candidate in materials:
            mismatch = _stress(strain, candidate)-equilibrium
            square = np.sum((scale*metric(mismatch, candidate.nu))**2)
            value = (square*E+model.nx**2*L*tail)/candidate.modulus
            compliance = max(compliance, value)
    variance = pixel_variance(varying)
    corrected = projection+.5*K*(d-back @ mean @ back.T)
    load_map = area*corrected
    moments = np.array([load_map.sum(), *_first_moments(varying,mean,x,w,a,W,K)])
    inv = np.linalg.inv(legendre.legvander(x, len(x)-1))
    if model.guide_min is not None:
        # Evaluate S_xy at x=L. P_j(1)=1, so the trace weights sum
        # the Legendre coefficients. The rigid trial has zero guide slip.
        shear = (inv.sum(axis=0) @ equilibrium[3].reshape(len(x), -1)).reshape(area.shape)
        reaction = shear+model.ny*projection
        square = np.sum(area*reaction**2)+model.ny**2*tail
        compliance += square/model.guide_min
    coeff = inv @ varying @ inv.T
    upper = offset+coeff[0,0]+abs(coeff.ravel()[1:]).sum()
    return mean, moments, compliance, variance, upper
