"""Independent high precision film and mean at fixed transferred samples."""


def check(mass, temperature_K, displacement_m, layer, reference_K, wavelength_nm, mean_r):
    from mpmath import mp
    ctx = mp.clone()
    ctx.dps = 50
    f = ctx.mpf
    k = 4*ctx.pi/f(wavelength_nm)
    n0, h0 = f(layer["n"]), f(layer["thickness_nm"])
    dn, alpha = f(layer["dn_dK"]), f(layer["expansion_per_K"])
    terms = []
    for w, temp, u in zip(mass, temperature_K, displacement_m, strict=True):
        dt = f(temp)-f(reference_K)
        n = n0+dt*dn
        h = h0*(1+dt*alpha)
        # Equivalent characteristic-matrix form at normal incidence.
        phase = k*n*h/2
        s = ctx.sin(phase)
        r = 1j*(n*n-1)*s/(2*n*ctx.cos(phase)-1j*(n*n+1)*s)
        terms.append(f(w)*r*ctx.expj(k*f(u[2])*10**9))
    value = ctx.fsum(terms)
    return dict(fixed_sample_mean_50dps=[ctx.nstr(v, 50) for v in (value.real, value.imag)],
                fixed_sample_error=float(abs(value-ctx.mpc(*mean_r))))


def endpoints(mass, bary, face, fields, layer, reference_K, wavelength_nm, row, *, signs=(-1, 1)):
    """Reconstruct both endpoint fields from nodal data at fixed rule and mass."""
    from mpmath import mp
    ctx = mp.clone()
    ctx.dps = 50
    f = ctx.mpf
    k = 4*ctx.pi/f(wavelength_nm)
    body = fields["structure"]
    mids = {tuple(sorted(edge)): u[2] for edge, u in zip(
        body["mid_edges"], body["mid_displacement_m"], strict=True)}
    z = [body["displacement_m"][i][2] for i in face]
    z.extend(mids[tuple(sorted((i, j)))] for i, j in zip(face, face[1:]+face[:1]))
    base = [f(fields["temperature_K"][i])-f(reference_K) for i in face]
    gain = list(map(f, row["gain_imag"]))
    result = []
    for sign in signs:
        index = 0 if sign == -1 else -1
        temp = [a+sign*f(b) for a, b in zip(base, row["temperature_K"], strict=True)]
        axial = [f(a)+sign*f(b) for a, b in zip(z, row["axial_m"], strict=True)]
        terms = []
        for w, coords in zip(mass, bary, strict=True):
            a, b, c = map(f, coords)
            shape = [a*(2*a-1), b*(2*b-1), c*(2*c-1), 4*a*b, 4*b*c, 4*c*a]
            height = ctx.fdot(shape, axial)
            dt = ctx.fdot([a, b, c], temp)
            n = f(layer["n"])+dt*f(layer["dn_dK"])
            h = f(layer["thickness_nm"])*(1+dt*f(layer["expansion_per_K"]))
            phi = k*n*h/2
            s = ctx.sin(phi)
            r = 1j*(n*n-1)*s/(2*n*ctx.cos(phi)-1j*(n*n+1)*s)
            factor = 1+1j*sign*ctx.fdot([a, b, c], gain)
            terms.append(f(w)*factor*r*ctx.expj(k*height*10**9))
        value = ctx.fsum(terms)
        error = abs(value-ctx.mpc(*row["mean_r"][index]))
        result.append(dict(parameter=sign, mean_50dps=[ctx.nstr(t, 50) for t in
                           (value.real, value.imag)], absolute_error=float(error)))
    return result
