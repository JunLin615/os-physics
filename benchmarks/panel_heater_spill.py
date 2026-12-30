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


def spill_energy(contrast):
    """Upper squared static dual norm in W K of a 0.1 W load relocation."""
    compliance = bead_compliance(contrast)
    g = (1-F(contrast), 1+F(contrast))
    axial = F(1, 20)
    # Each half of the shielded patch receives 50 mW, and the bead
    # loses 100 mW. Eliminate the face in the relaxed energy form.
    face = sum(F(91, 3000)/(h+axial) for h in g)
    residual = sum(h/(h+axial)/20 for h in g)-F(1, 10)
    return face+compliance*residual**2


def spill_cost(contrast, seconds, gain, fraction):
    """Peak bead error in K, including a passive unit-gain readout filter."""
    if not (0 <= fraction <= 1 and 0 <= seconds < float("inf") and 0 <= gain < float("inf")):
        raise ValueError("check spill fraction, heater duration and gain")
    # d(T' C T)/dt <= load' inv(K) load / 2 by completing the square.
    # C >= 0.00205 e_bead e_bead'. Round the root upward in K.
    square = spill_energy(contrast)*F(seconds)*(F(gain)*F(fraction))**2/F(41, 10000)
    scale = 10**18
    floor = isqrt(square*scale**2//1)
    return F(floor+int(floor**2 < square*scale**2), scale)
