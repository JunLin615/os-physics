"""Forward vector angular spectrum on a zero-padded relay aperture."""
import numpy as np


def propagate(field, pitch, wavelength, path, distance, shift, padding):
    n, _, _, ny, nx = field.shape
    z = np.asarray(distance,float)
    if (type(padding) is not int or padding < 2 or z.shape != (n,) or
            not np.isfinite(z).all() or min(z) < 0):
        raise ValueError("give nonnegative angular_m per port and integer padding >= 2")
    # A singleton axis is invariant, as in a slab mode.
    h, w = (a*padding if a>1 else a for a in (ny,nx))
    guard = pitch*np.array([w-nx,h-ny])/2
    if np.any(np.abs(shift) > guard):
        raise ValueError("increase padding for angular walkoff")
    fx,fy = np.meshgrid(np.fft.fftfreq(w,pitch[0]),np.fft.fftfreq(h,pitch[1]))
    r2 = wavelength**2*(fx**2+fy**2)
    forward = r2 < 1
    kz = np.sqrt(np.maximum(0.,1-r2))
    axis = np.stack([wavelength*fx,wavelength*fy,kz])[:,None]
    output = np.empty_like(field)
    outside, rejected, parallel = [], [], []
    audits = []
    # Negative phase slope in cycles per spatial frequency is a translation.
    slopes = np.divide(axis[:2,0], kz, out=np.zeros((2,h,w)), where=forward)
    for i in range(n):
        spectrum = np.fft.fft2(field[i],s=(h,w),axes=(-2,-1),norm="ortho")
        rejected.append(float(np.sum(abs(spectrum[...,~forward])**2)))
        spectrum[...,~forward] = 0.
        along = np.sum(axis*spectrum,axis=0)
        parallel.append(float(np.sum(abs(along)**2)))
        spectrum -= axis*along
        bins = np.sum(abs(spectrum)**2, axis=(0,1))
        displacement = z[i]*slopes+shift[i,:,None,None]
        at_risk = np.any(abs(displacement) > guard[:,None,None], axis=0)
        # Triangle inequality on the Fourier series of the vector envelope,
        # including all incoherent components in the vector norm.
        upper = float(np.sqrt(bins).sum()**2/(h*w))
        # Remove the on-axis carrier. The path term supplies it separately.
        cycles = ((path[i]%wavelength)/wavelength - shift[i,0]*fx - shift[i,1]*fy
                  - z[i]/wavelength*r2/(1+kz))
        phased = spectrum*np.exp(2j*np.pi*cycles)
        wave = np.fft.ifft2(phased,norm="ortho")
        # The impedance-scaled magnetic envelope is k_hat cross E per bin.
        # Sum incoherent components only after forming the local signed flux.
        hx = np.fft.ifft2(axis[1]*phased[2]-axis[2]*phased[1], norm="ortho")
        hy = np.fft.ifft2(axis[2]*phased[0]-axis[0]*phased[2], norm="ortho")
        normal = (wave[0]*hy.conj()-wave[1]*hx.conj()).real.sum(axis=0)
        crop = normal[:ny, :nx]
        output[i] = wave[...,:ny,:nx]
        outside.append(float(np.sum(abs(wave[...,ny:,:])**2)+np.sum(abs(wave[...,:ny,nx:])**2)))
        pixels = np.sum(abs(output[i])**2, axis=(0,1))
        peak = np.unravel_index(pixels.argmax(), pixels.shape)
        audits.append(dict(
            nyquist_sine_xy=[float(wavelength/(2*d)) if m > 1 else None
                             for d,m in zip(pitch,(nx,ny))],
            guard_xy_m=guard.tolist(), outside_guard_W=float(bins[at_risk].sum()),
            propagating_W=float(bins.sum()), cropped_W=float(pixels.sum()),
            normal_pixel_W=crop.tolist(), outside_normal_W=float(normal.sum()-crop.sum()),
            flux_xyz_W=np.sum(axis[:,0]*bins, axis=(1,2)).tolist(),
            sampled_peak_W=float(pixels[peak]), sampled_peak_yx=list(map(int,peak)),
            continuous_peak_W=None, continuous_upper_W=upper))
    return output, dict(angular_audit=audits, escaped_W=outside, nonpropagating_W=rejected, parallel_W=parallel,
                        padded_shape=[h,w])
