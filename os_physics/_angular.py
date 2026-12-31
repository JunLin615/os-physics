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
    if np.any((np.abs(shift) > pitch*np.array([w-nx,h-ny])/2)):
        raise ValueError("increase padding for angular walkoff")
    fx,fy = np.meshgrid(np.fft.fftfreq(w,pitch[0]),np.fft.fftfreq(h,pitch[1]))
    r2 = wavelength**2*(fx**2+fy**2)
    forward = r2 < 1
    kz = np.sqrt(np.maximum(0.,1-r2))
    axis = np.stack([wavelength*fx,wavelength*fy,kz])[:,None]
    output = np.empty_like(field)
    outside, rejected, parallel = [], [], []
    for i in range(n):
        spectrum = np.fft.fft2(field[i],s=(h,w),axes=(-2,-1),norm="ortho")
        rejected.append(float(np.sum(abs(spectrum[...,~forward])**2)))
        spectrum[...,~forward] = 0.
        along = np.sum(axis*spectrum,axis=0)
        parallel.append(float(np.sum(abs(along)**2)))
        spectrum -= axis*along
        # Remove the on-axis carrier. The path term supplies it separately.
        cycles = ((path[i]%wavelength)/wavelength - shift[i,0]*fx - shift[i,1]*fy
                  - z[i]/wavelength*r2/(1+kz))
        wave = np.fft.ifft2(spectrum*np.exp(2j*np.pi*cycles),norm="ortho")
        output[i] = wave[...,:ny,:nx]
        outside.append(float(np.sum(abs(wave[...,ny:,:])**2)+np.sum(abs(wave[...,:ny,nx:])**2)))
    return output, dict(escaped_W=outside, nonpropagating_W=rejected, parallel_W=parallel,
                        padded_shape=[h,w])
