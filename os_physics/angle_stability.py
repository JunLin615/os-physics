"""Overlapping Allan statistics for synchronous pointing records."""
from collections import Counter
from fractions import Fraction as Q
from math import cos, fsum, hypot, isfinite, pi, sin, sqrt


def _value(x):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError("expected finite numeric entries or null for gaps")
    return Q(x)


def solve(*, source, sample_rate_Hz, angles_rad, average_counts, stationary=None,
          shared_sources=None):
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
    if shared_sources is not None:
        if stationary is not None:
            raise ValueError("choose marginal spectra or shared sources")
        spectra, differences, cross = _project(shared_sources, names)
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
            if stationary is not None or shared_sources is not None:
                pairs = Counter(j-i for i in starts for j in starts if j >= i)
                def predict(s):
                    return _prediction(s, rate, count, pairs, m)
                row["fixed_mask_gaussian"] = [predict(s) for s in spectra]
                if shared_sources is not None:
                    row["differential_gaussian"] = [[predict(s) for s in line] for line in differences]
                    row["joint_gaussian"] = [[_joint(s, rate, count, pairs, m) for s in line]
                                              for line in cross]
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


def _line(f, rate, m):
    q = f/rate % 1
    if (m*q) % 1 == 0:
        return q, 0.
    phase = m*q % 1
    s = sin(pi*float(min(phase, 1-phase)))
    gain = s/(m*sin(pi*float(min(q, 1-q))))
    return q, 2*(gain*s)**2


def _moments(spectrum, rate, n, pairs, m):
    """Lag-zero covariance and square root of covariance of variance estimates."""
    white, lines = spectrum
    powers = []
    for f, real, imag in lines:
        q, weight = _line(f, rate, m)
        if (m*q) % 1 == 0:
            continue
        a, b = float(real)*weight, float(imag)*weight
        if (real and not a) or (imag and not b):
            raise ArithmeticError("filtered line below binary64 range")
        powers.append((q, a, b))

    def components(h):
        overlap = 2*max(m-h, 0)-max(m-abs(h-m), 0)
        even = [float(white*overlap/(2*m*m))]
        odd = []
        for q, a, b in powers:
            x = h*q % 1
            # Keep signed folding and exact quarter-cycle cancellations.
            if (4*x).denominator == 1:
                c, s = ((1, 0), (0, 1), (-1, 0), (0, -1))[int(4*x)]
            else:
                phase = 2*pi*float(x if x <= Q(1, 2) else x-1)
                c, s = cos(phase), sin(phase)
            even.append(a*c)
            odd.append(b*s)
        return fsum(even), fsum(odd)

    if white and not float(white/m):
        raise ArithmeticError("white covariance below binary64 range")
    # Cij(h)^2 + Cij(-h)^2 = 2*(even^2 + odd^2).
    root = hypot(*(sqrt(2*count*(1 if h == 0 else 2))*v/n
                   for h, count in pairs.items() for v in components(h)))
    return components(0)[0], root


def _prediction(spectrum, rate, n, pairs, m):
    white, lines = spectrum
    spec = white, [(f, p, 0) for f, p in lines]
    mean, scatter = _moments(spec, rate, n, pairs, m)
    return dict(expected_variance_rad2=mean, variance_std_rad2=scatter)


def _joint(spectrum, rate, n, pairs, m):
    mean, root = _moments(spectrum, rate, n, pairs, m)
    covariance = root*root
    if not isfinite(covariance) or (root and not covariance):
        raise ArithmeticError("estimator covariance outside binary64 range")
    return dict(expected_allan_covariance_rad2=mean, variance_estimator_covariance_rad4=covariance)


def _project(sources, names):
    """Independent drivers, each coherent across channels. Project before squaring."""
    if not isinstance(sources, list) or not sources:
        raise ValueError("need a nonempty list of shared sources")
    white, lines = [], []
    for source in sources:
        if not isinstance(source, dict) or not isinstance(source.get("rms_rad"), dict):
            raise ValueError("expected named rms_rad")
        values = source["rms_rad"]
        if values.keys() != set(names):
            raise ValueError("rms_rad must match channels")
        if set(source) == {"rms_rad"}:
            white.append([_value(values[k]) for k in names])
        elif set(source) == {"rms_rad", "frequency_Hz"}:
            f = _value(source["frequency_Hz"])
            if f < 0 or any(not isinstance(v, list) or len(v) != 2 for v in values.values()):
                raise ValueError("need nonnegative frequency and real/imaginary pairs")
            lines.append((f, [tuple(map(_value, values[k])) for k in names]))
        else:
            raise ValueError("unknown shared source field")

    def project(i, j=None):
        def power(vector):
            return (vector[i]-vector[j])**2 if j is not None else vector[i]**2
        noise = sum(map(power, white), Q())
        tones = [(f, sum(map(power, zip(*values)))) for f, values in lines]
        return noise, tones

    def cross(i, j):
        noise = sum((v[i]*v[j] for v in white), Q())
        tones = []
        for f, values in lines:
            a, b = values[i]
            c, d = values[j]
            tones.append((f, a*c+b*d, b*c-a*d))
        return noise, tones

    indices = range(len(names))
    return ([project(i) for i in indices],
            [[project(i, j) for j in indices] for i in indices],
            [[cross(i, j) for j in indices] for i in indices])
