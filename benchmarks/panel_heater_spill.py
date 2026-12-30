"""Energy bounds when some direct bead heating is relocated onto the contact patch."""
from fractions import Fraction as F
from math import isqrt


def bead_compliance(contrast):
    """Upper static K/W at the bead by relaxing lateral conduction."""
    c = F(contrast)
    if abs(c) > 1:
        raise ValueError("depth contrast must lie in [-1, 1]")
    axial = F(1, 20)
    return 1/(F(1, 100)+sum(h*axial/(h+axial)/10 for h in (1-c, 1+c)))


def patch_limits(contrast, peak_W_m2):
    """Endpoint bounds (lower-quarter W, upper-quarter W, W K) at full relocation."""
    compliance = bead_compliance(contrast)
    # 10 mm square in unit coordinates, each contact half has area 0.1.
    if not 5000 <= peak_W_m2 < float("inf"):
        raise ValueError("full relocation requires at least 5000 W/m² over the patch")
    peak = F(peak_W_m2)/10000
    total, axial = F(1, 10), F(1, 20)
    largest = min(peak/10, total)
    g = (1+F(contrast), 1-F(contrast))
    endpoints = []
    for low in sorted({total-largest, largest}):
        # Bound integral q² by peak times integral q on each half.
        # The remaining quadratic is convex in the lower-quarter power.
        loads = (low, total-low)
        face = sum(peak*p/(h+axial) for p, h in zip(loads, g))
        residual = sum(h*p/(h+axial) for p, h in zip(loads, g))-total
        endpoints.append((*loads, face+compliance*residual**2))
    return endpoints


def spill_energy(contrast, peak_W_m2=None):
    """Upper squared static dual norm in W K of a 0.1 W load relocation."""
    if peak_W_m2 is not None:
        return max(d for _, _, d in patch_limits(contrast, peak_W_m2))
    compliance = bead_compliance(contrast)
    g = (1-F(contrast), 1+F(contrast))
    axial = F(1, 20)
    # Each half of the shielded patch receives 50 mW, and the bead
    # loses 100 mW. Eliminate the face in the relaxed energy form.
    face = sum(F(91, 3000)/(h+axial) for h in g)
    residual = sum(h/(h+axial)/20 for h in g)-F(1, 10)
    return face+compliance*residual**2


def spill_cost(contrast, seconds, gain, fraction, peak_W_m2=None):
    """Peak bead error in K, including a passive unit-gain readout filter."""
    if not (0 <= fraction <= 1 and 0 <= seconds < float("inf") and 0 <= gain < float("inf")):
        raise ValueError("check spill fraction, heater duration and gain")
    # d(T' C T)/dt <= load' inv(K) load / 2 by completing the square.
    # C >= 0.00205 e_bead e_bead'. Round the root upward in K.
    square = spill_energy(contrast, peak_W_m2)*F(seconds)*(F(gain)*F(fraction))**2/F(41, 10000)
    scale = 10**18
    floor = isqrt(square*scale**2//1)
    return F(floor+int(floor**2 < square*scale**2), scale)
