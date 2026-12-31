"""Separate and propagate periodic vector planes using both tangential traces."""
import numpy as np


def solve(packet, *, forward_m=0., reverse_m=0., impedance_ohm=None, grazing_cos=1e-7):
    """Split SI peak phasors into coherent outgoing waves along +z and -z.

    Use the Photonics vector_half_space layout on a uniform periodic grid.
    Distances point away from the sampled plane. The independent normal
    components test consistency and do not enter the tangential inversion.
    """
    from scipy.constants import mu_0, c

    if (packet.get("method") != "vector_half_space" or packet.get("status") != "propagated"
            or not isinstance(packet.get("source"), str) or not packet["source"].strip()):
        raise ValueError("give a signed vector_half_space packet with source")
    plane = packet["plane"]
    n, wave, dx, dy = (plane[k] for k in ("n", "wavelength_nm", "dx_nm", "dy_nm"))
    if (plane["field_unit_v_m"] != 1 or any(type(x) not in (int, float) or not 0 < x < np.inf
                                           for x in (n, wave, dx, dy))):
        raise ValueError("use SI fields and positive finite index, wavelength and pitch")
    impedance = mu_0*c/n if impedance_ohm is None else impedance_ohm
    origin = np.asarray(packet["origin_nm"], float)
    if (origin.shape != (2,) or not np.isfinite(origin).all()
            or any(type(x) not in (int, float) or not np.isfinite(x)
                   for x in (forward_m, reverse_m, impedance, grazing_cos, packet["output_z_nm"]))
            or min(forward_m, reverse_m) < 0 or impedance <= 0 or not 0 <= grazing_cos < 1):
        raise ValueError("check coordinates, outgoing distances, medium impedance and grazing_cos")

    def vector(parts):
        a = np.asarray(parts, float)
        if a.ndim != 4 or a.shape[0] != 3 or a.shape[3] != 2 or not a.size or not np.isfinite(a).all():
            raise ValueError("give finite xyz grids of real and imaginary pairs")
        return a[...,0]+1j*a[...,1]

    def flux(e, h):
        return .5*(e[0]*h[1].conj()-e[1]*h[0].conj()).real

    e = vector([plane["ex"], plane["ey"], packet["ez_V_m"]])
    h = vector([packet["H_A_m"][k] for k in "xyz"])
    recorded = np.asarray(packet["flux_z_W_m2"], float)
    if (e.shape != h.shape or recorded.shape != e.shape[1:]
            or not np.allclose(recorded, flux(e,h), atol=0, rtol=1e-12)):
        raise ValueError("match signed normal flux and phasor grids")
    area = dx*dy*1e-18
    ny, nx = recorded.shape
    x, y = np.meshgrid(np.fft.fftfreq(nx, dx), np.fft.fftfreq(ny, dy))
    radius = np.hypot(x,y)
    q = radius*wave/n
    # u is parallel to the transverse wave vector, v = z cross u.
    u = np.divide(x, radius, out=np.ones_like(x), where=radius>0)
    v = np.divide(y, radius, out=np.zeros_like(y), where=radius>0)
    kz = np.sqrt((1-q*q).astype(complex))
    omitted = abs(kz) <= grazing_cos
    safe = np.where(omitted, 1., kz)

    def components(field):
        a, b, _ = np.fft.fft2(field)
        return u*a+v*b, u*b-v*a

    eu, ev = components(e)
    hu, hv = components(impedance*h)
    base = np.zeros((2, *e.shape), complex)
    result = dict(source=packet["source"], impedance_ohm=impedance, grazing_cos=grazing_cos,
                  omitted_bins=int(omitted.sum()), evanescent_bins=int(((q>1)&~omitted).sum()),
                  input_W=float(recorded.sum()*area))

    def pairs(a):
        return np.stack((a.real, a.imag), axis=-1).tolist()

    for side, sign, distance in (("forward",1,forward_m), ("reverse",-1,reverse_m)):
        # Tangential TM and TE electric amplitudes. Use the decaying root
        # for both outward propagations, including subwavelength spectra.
        p = np.where(omitted, 0., (eu+sign*kz*hv)/2)
        s = np.where(omitted, 0., (ev-sign*hu/safe)/2)
        electric = np.array([u*p-v*s, v*p+u*s, -sign*q*p/safe])
        magnetic = sign*np.array([-u*kz*s-v*p/safe, -v*kz*s+u*p/safe, sign*q*s])/impedance
        spectrum = np.array([electric, magnetic])
        incident = np.fft.ifft2(spectrum)
        base += incident
        phase = np.exp(2j*np.pi*(distance*1e9*n/wave)*kz)
        E, H = np.fft.ifft2(spectrum*phase)
        normal = flux(E,H)
        result[side] = dict(
            source=packet["source"], method="periodic_angular_spectrum", status="propagated",
            direction=side, origin_nm=origin.tolist(), output_z_nm=packet["output_z_nm"]+sign*distance*1e9,
            plane=dict(n=n, wavelength_nm=wave, dx_nm=dx, dy_nm=dy, field_unit_v_m=1,
                       ex=pairs(E[0]), ey=pairs(E[1])),
            ez_V_m=pairs(E[2]), H_A_m={k:pairs(a) for k,a in zip("xyz",H)},
            flux_z_W_m2=normal.tolist(), signed_W=float(normal.sum()*area),
            source_signed_W=float(flux(*incident).sum()*area))
    difference = np.array([e,h])-base
    result.update(peak_E_error_V_m=float(abs(difference[0]).max()),
                  peak_H_error_A_m=float(abs(difference[1]).max()),
                  omitted_W=float((recorded-flux(*base)).sum()*area),
                  cross_W=float(flux(*base).sum()*area-sum(result[k]["source_signed_W"]
                                                           for k in ("forward","reverse"))))
    return result
