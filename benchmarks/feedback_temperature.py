"""One shared real calibration variable at fixed spatial quadrature."""
import numpy as np

from .feedback_bound import film_bound


def sweep(mass, bary, shift, dt, layer, wavelength_nm, temperature_K, gain_imag,
          panels=16, radius=4., axial_m=None):
    """Bound the mean field along a one-parameter temperature and gain change."""
    t, g = np.asarray(temperature_K, float), np.asarray(gain_imag, float)
    if (t.shape != (3,) or g.shape != (3,) or not np.isfinite([t, g]).all()
            or type(panels) is not int or panels < 1 or not 0 < radius < np.inf):
        raise ValueError("need two finite vertex triples, positive panels and radius")
    d, gain = bary @ t, bary @ g
    z = np.zeros(6) if axial_m is None else np.asarray(axial_m, float)
    if z.shape != (6,) or not np.isfinite(z).all():
        raise ValueError("supply six finite axial changes in m (0,1,2,01,12,20)")
    edge = bary*np.roll(bary, -1, axis=1)
    dz = (bary*(2*bary-1)) @ z[:3] + 4*edge @ z[3:]
    slope = 4*np.pi*dz/(wavelength_nm*1e-9)
    phase = mass*np.exp(1j*shift)
    n0, h0 = layer["n"], layer["thickness_nm"]
    dn, alpha = layer["dn_dK"], layer["expansion_per_K"]

    def field(u):
        delta = dt+u*d
        n, h = n0+delta*dn, h0*(1+alpha*delta)
        if np.any(n <= 0) or np.any(h <= 0):
            raise ValueError("temperature change leaves the positive film model")
        r = (1-n)/(1+n)
        loop = np.exp((4j*np.pi/wavelength_nm)*n*h)
        return phase @ (np.exp(1j*u*slope)*(1+1j*u*gain)*r*(1-loop)/(1-r*r*loop))

    nominal = field(0.)
    samples = np.linspace(-1., 1., panels+1)
    values = np.array([field(u) for u in samples])
    result = dict(parameters=samples.tolist(), mean_r=np.column_stack(
        (values.real, values.imag)).tolist(), nominal_r=[nominal.real, nominal.imag],
        temperature_K=t.tolist(), gain_imag=g.tolist(), axial_m=z.tolist(), radius=radius)
    # A common disk bound for circles centered anywhere along [-1,1].
    center = float((dt.min()+dt.max())/2)
    spread = np.max(abs(dt-center))+(1+radius)*np.max(abs(d))
    try:
        film = film_bound(layer, wavelength_nm, center, spread)
    except ValueError as exc:
        return dict(result, unresolved=str(exc))
    # On a complex circle about real u the height phase grows with Im(u).
    growth = radius*max(abs(slope))
    if growth > 700:
        return dict(result, unresolved="axial phase continuation outside numerical range")
    majorant = np.exp(growth)*film*(abs(mass) @ (1+(1+radius)*abs(gain)))
    # Cauchy on the second derivative and linear interpolation remainder.
    error = float(majorant)/radius/radius/panels/panels
    if not 0 < error < np.inf:
        return dict(result, unresolved="chord error outside numerical range")
    result["chord_error"] = error
    if abs(nominal) == 0:
        return dict(result, unresolved="zero nominal mean")
    rotated = values*(nominal.conjugate()/abs(nominal))
    if np.min(rotated.real) <= error:
        return dict(result, unresolved="cannot confine the phase to a common half-plane")
    angles = np.angle(rotated)
    delta = np.arcsin(error/abs(values))
    result.update(sample_shift_rad=[float(min(angles)), float(max(angles))],
                  shift_range_rad=[float(min(angles-delta)), float(max(angles+delta))])
    return result


def spatial_range(row, allowance, *, area_allowance=0.):
    """Enclose continuous calibration and spatial integration together."""
    if "unresolved" in row:
        return dict(unresolved=row["unresolved"])
    if not 0 <= allowance < np.inf:
        raise ValueError("expected finite nonnegative spatial allowance")
    # Bound each normalized mean and vertex moment uniformly over real u.
    # The chord estimate covers only the quadrature curve between u samples.
    if not 0 <= area_allowance < np.inf:
        raise ValueError("need finite nonnegative area allowance")
    error = area_allowance+row["chord_error"]+allowance*(1+sum(abs(x) for x in row["gain_imag"]))
    nominal = complex(*row["nominal_r"])
    values = np.array([complex(*z) for z in row["mean_r"]])
    rotated = values*(nominal.conjugate()/abs(nominal))
    result = dict(gauss_bound=allowance, combined_radius=error)
    if allowance >= abs(nominal) or min(rotated.real) <= error:
        return dict(result, unresolved="spatial error leaves relative phase unresolved")
    # The true u=0 reference also differs from the computed nominal.
    reference = np.arcsin(allowance/abs(nominal))
    delta = np.arcsin(error/abs(values))+reference
    angles = np.angle(rotated)
    return dict(result, nominal_half_width_rad=float(reference),
                shift_range_rad=[float(min(angles-delta)), float(max(angles+delta))])
