"""Overlapping Allan statistics for synchronous pointing records."""
from collections import Counter
from fractions import Fraction as Q
from math import cos, fsum, hypot, isfinite, pi, sin, sqrt


def _value(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("expected finite numeric entries or null for gaps")
    return Q(x)


def solve(*, source, sample_rate_Hz, angles_rad, average_counts, stationary=None):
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
    if stationary is not None:
        if not isinstance(stationary, dict) or stationary.keys() != angles_rad.keys():
            raise ValueError("stationary spectra must match channel names")
        spectra = [_spectrum(stationary[k]) for k in names]
    prefix = [[Q()] for _ in names]
    gaps = [0]
    for row in zip(*angles_rad.values()):
        gaps.append(gaps[-1]+int(None in row))
        for sums, x in zip(prefix, row):
            sums.append(sums[-1]+(_value(x) if x is not None else 0))

    results = []
    for m in average_counts:
        starts = []
        gram = [[Q() for _ in names] for _ in names]
        possible = n-2*m+1
        for i in range(possible):
            if gaps[i+2*m] != gaps[i]:
                continue
            starts.append(i)
            delta = [s[i+2*m]-2*s[i+m]+s[i] for s in prefix]
            for j, x in enumerate(delta):
                for k in range(j+1):
                    gram[j][k] += x*delta[k]
        count = len(starts)
        row = dict(samples=m, duration_s=float(m/rate), pairs=count, rejected=possible-count)
        if count:
            if stationary is not None:
                row["fixed_mask_gaussian"] = [_prediction(s, rate, starts, m) for s in spectra]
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


def _spectrum(spec):
    if not isinstance(spec, dict) or set(spec) != {"white_rad2", "lines"}:
        raise ValueError("supply white_rad2 and lines per channel")
    white = _value(spec["white_rad2"])
    if white < 0 or not isinstance(spec["lines"], list):
        raise ValueError("need nonnegative white_rad2 and a list of lines")
    lines = []
    for line in spec["lines"]:
        if not isinstance(line, list) or len(line) != 2:
            raise ValueError("each line needs [frequency_Hz, variance_rad2]")
        f, power = map(_value, line)
        if min(f, power) < 0:
            raise ValueError("negative frequency or power")
        lines.append((f, power))
    return white, lines


def _prediction(spectrum, rate, starts, m):
    """Scalar Gaussian quadratic-form moments conditional on a fixed mask."""
    white, lines = spectrum
    powers = []
    for f, variance in lines:
        q = f/rate % 1
        if (m*q) % 1 == 0:
            continue
        q = min(q, 1-q)
        phase = m*q % 1
        s = sin(pi*float(min(phase, 1-phase)))
        gain = s/(m*sin(pi*float(q)))
        powers.append((q, float(variance)*2*(gain*s)**2))

    def covariance(h):
        # Covariance of mean differences divided by sqrt(2).
        overlap = 2*max(m-h, 0)-max(m-abs(h-m), 0)
        return fsum([float(white*overlap/(2*m*m))] +
                    [p*cos(2*pi*float(h*q % 1)) for q, p in powers])

    n = len(starts)
    pairs = Counter(j-i for i in starts for j in starts if j >= i)
    mean = covariance(0)
    scatter = hypot(*(sqrt(2*count*(1 if h == 0 else 2))*covariance(h)/n
                      for h, count in pairs.items()))
    return dict(expected_variance_rad2=mean, variance_std_rad2=scatter)
