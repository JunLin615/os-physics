"""Cycle checks for reciprocal thermal ports with unknown separable calibrations."""
from math import asin, atan2, exp, fsum, hypot, isfinite, log, log1p, pi, remainder
from sys import float_info


def _polar(row):
    if (not isinstance(row,list) or len(row) not in (2,3)
            or any(type(x) not in (int,float) or not isfinite(x) for x in row)
            or row[-1]<0):
        raise ValueError("use [real,error] or [real,imaginary,disk radius]")
    real, radius = row[0],row[-1]
    imag = row[1] if len(row)==3 else 0.
    modulus = hypot(real,imag)
    if not isfinite(modulus):
        raise ArithmeticError("unresolved amplitude")
    if modulus<=radius or modulus-radius<=16*float_info.epsilon*modulus:
        return None
    # Keep log bounds finite when modulus+radius overflows.
    lo = log(modulus-radius)
    hi = log(modulus)+log1p(radius/modulus)
    angle = asin(radius/modulus) if len(row)==3 else 0.
    return lo,hi,atan2(imag,real),angle


def _ratio(x):
    try:
        value = exp(x)
    except OverflowError:
        return None
    return value or None


def solve(*, forward, reverse):
    """Use matching rows for i<-i+1 and i+1<-i around one cycle."""
    if (not isinstance(forward,list) or not isinstance(reverse,list)
            or len(forward)!=len(reverse) or len(forward)<3):
        raise ValueError("supply both directions of at least three matched port pairs")
    parts = [_polar(row) for row in forward+reverse]
    if None in parts:
        return dict(status="unresolved_zero",
                    zero_rows=[["forward" if i<len(forward) else "reverse",i%len(forward)]
                               for i,row in enumerate(parts) if row is None])
    a,b = parts[:len(forward)],parts[len(forward):]
    low = fsum([r[0] for r in a]+[-r[1] for r in b])
    high = fsum([r[1] for r in a]+[-r[0] for r in b])
    phase = remainder(fsum([r[2] for r in a]+[-r[2] for r in b]),2*pi)
    width = min(pi,fsum(r[3] for r in parts))
    # Avoid interpreting cancellation near the boundary as an exclusion.
    guard = 16*float_info.epsilon*fsum(1+abs(r[0])+abs(r[1]) for r in parts)
    amplitude_miss = low>guard or high< -guard
    phase_miss = abs(phase)>width+guard
    return dict(status="excluded" if amplitude_miss or phase_miss else "not_excluded",
                log_magnitude=[low,high],magnitude=[_ratio(low),_ratio(high)],
                phase_rad=phase,phase_radius_rad=width,
                magnitude_excludes=amplitude_miss,phase_excludes=phase_miss,
                roundoff_guard=guard)
