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
