"""Surface temperature at the crest and trough of a synthetic cosine release."""
import json
from math import isfinite, tau

from .release_slab import surface


def profile(wavelength_m, mean_J_m2=.125):
    if not isfinite(wavelength_m) or wavelength_m <= 0 or not isfinite(mean_J_m2) or mean_J_m2 < 0:
        raise ValueError("positive wavelength and nonnegative energy required")
    a = (9., 1e6, .0001, 3e-5, "fixed")
    b = (1., 1e6, .0001, 1e-5, "fixed")
    result = dict(wavelength_m=wavelength_m, mean_J_m2=mean_J_m2)
    for key, left, right in (("a", a, b), ("b", b, a)):
        mean = mean_J_m2*surface(left, right, .001, 0.)
        amplitude = mean_J_m2*surface(left, right, .001, tau/wavelength_m)
        result[key] = dict(mean_K=mean, crest_K=mean+amplitude, trough_K=mean-amplitude)
    return result


if __name__ == "__main__":
    for wavelength in (1e-2, .001, .0001):
        print(json.dumps(profile(wavelength), allow_nan=False))
