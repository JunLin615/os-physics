"""Overlapping Allan statistics for synchronous pointing records."""
from fractions import Fraction as Q
from math import isfinite, sqrt


def _value(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("expected finite numeric entries or null for gaps")
    return Q(x)


def solve(*, source, sample_rate_Hz, angles_rad, average_counts):
    """Keep one common set of complete adjacent block pairs at each duration."""
    rate = _value(sample_rate_Hz)
    if rate <= 0 or not isinstance(source, str) or not source.strip():
        raise ValueError("name the source and supply a positive sample rate")
    if not isinstance(angles_rad, dict) or not angles_rad or any(
            not isinstance(k, str) or not k.strip() or not isinstance(v, list)
            for k, v in angles_rad.items()):
        raise ValueError("supply named synchronous angle lists")
    n = len(next(iter(angles_rad.values())))
    if any(len(row) != n for row in angles_rad.values()):
        raise ValueError("use equal record lengths and null for missing samples")
    if (not isinstance(average_counts, list) or not average_counts
            or any(type(m) is not int or not 1 <= 2*m <= n for m in average_counts)):
        raise ValueError("positive integer counts must fit two blocks")

    # Accumulate the stored samples exactly so large common motion does
    # not erase a small differential signal when squaring or averaging.
    names = list(angles_rad)
    prefix = [[Q()] for _ in names]
    gaps = [0]
    for row in zip(*angles_rad.values()):
        gaps.append(gaps[-1]+int(None in row))
        for sums, x in zip(prefix, row):
            sums.append(sums[-1]+(_value(x) if x is not None else 0))

    results = []
    for m in average_counts:
        count = 0
        gram = [[Q() for _ in names] for _ in names]
        possible = n-2*m+1
        for i in range(possible):
            if gaps[i+2*m] != gaps[i]:
                continue
            count += 1
            delta = [s[i+2*m]-2*s[i+m]+s[i] for s in prefix]
            for j, x in enumerate(delta):
                for k in range(j+1):
                    gram[j][k] += x*delta[k]
        row = dict(samples=m, duration_s=float(m/rate), pairs=count, rejected=possible-count)
        if count:
            scale = 2*count*m*m
            cov = [[gram[max(j, k)][min(j, k)]/scale for k in range(len(names))]
                   for j in range(len(names))]
            def number(q):
                value = float(q)
                if q and not value:
                    raise ArithmeticError("record covariance below binary64 range")
                return value
            row.update(allan_covariance_rad2=[[number(x) for x in line] for line in cov],
                       allan_deviation_rad=[sqrt(number(line[j])) for j, line in enumerate(cov)],
                       differential_deviation_rad=[
                           [sqrt(number(cov[j][j]+cov[k][k]-2*x)) for k, x in enumerate(line)]
                           for j, line in enumerate(cov)])
        results.append(row)
    return dict(source=source, channels=names, sample_rate_Hz=sample_rate_Hz, averages=results)
