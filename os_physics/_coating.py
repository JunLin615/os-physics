"""Local coherent s- or p-polarized stack on a deformed triangle."""
from cmath import exp, sqrt
from math import acos, degrees, isfinite, pi

import numpy as np


def _layer(delta, *, n, thickness_nm, dn_per_K=0., dk_per_K=0., alpha_per_K=0.):
    real, extinction = n
    index = complex(real+dn_per_K*delta, extinction+dk_per_K*delta)
    thickness = thickness_nm*(1+alpha_per_K*delta)
    if not (0 < index.real < np.inf and 0 <= index.imag < np.inf and 0 < thickness < np.inf):
        raise ValueError("need passive films with positive thickness and real index")
    return index, thickness


def response(triangle, direction, temperature, incident, *, source, wavelength_nm,
             ambient_n, substrate_n, layers, range_K, reference_K, polarization="s"):
    if polarization not in ("s", "p"):
        raise ValueError("select s or p polarization")
    low, high = range_K
    if (not isinstance(source, str) or not source.strip() or not layers
            or not all(0 < x < np.inf for x in (ambient_n, substrate_n, wavelength_nm))
            or not 0 < low < high < np.inf or not low <= reference_K <= high
            or not low <= temperature <= high):
        raise ValueError("check stack source, layers, optical media and temperature range")
    a, b, c = triangle
    normal = np.cross(b-a, c-a)
    cosine = min(1., float(-direction @ normal / np.linalg.norm(normal)))
    p2 = ambient_n**2*(1-cosine**2)
    if cosine <= 0 or p2 >= substrate_n**2:
        raise ValueError("use front incidence with a propagating substrate wave")
    q = [ambient_n*cosine]
    phases = []
    films = []
    for spec in layers:
        index, thickness = _layer(temperature-reference_K, **spec)
        kz = sqrt(index**2-p2)
        if kz == 0:
            raise ValueError("critical layer angle unsupported")
        q.append(kz)
        phases.append(exp(2j*pi*kz*thickness/wavelength_nm))
        films.append(dict(n=[index.real, index.imag], thickness_nm=thickness))
    q.append((substrate_n**2-p2)**.5)
    # Admittance for tangential electric field. The phase always uses kz.
    if polarization == "p":
        q = [kz+p2/kz for kz in q]
    # Sum internal round trips, starting from the exit interface.
    r = (q[-2]-q[-1])/(q[-2]+q[-1])
    t = 1+r
    for j in reversed(range(len(phases))):
        interface = (q[j]-q[j+1])/(q[j]+q[j+1])
        back = r*phases[j]**2
        divisor = 1+interface*back
        t *= (1+interface)*phases[j]/divisor
        r = (interface+back)/divisor
    reflected = abs(r)**2
    transmitted = abs(t)**2*q[-1]/q[0]
    absorbed = 1-reflected-transmitted
    if not isfinite(absorbed) or absorbed < -1e-12:
        raise ValueError("invalid stack power balance")
    return dict(layers=films, angle_deg=degrees(acos(cosine)), incident_W=incident,
                reflected_W=incident*reflected, transmitted_W=incident*transmitted,
                absorbed_W=incident*max(0., absorbed))
