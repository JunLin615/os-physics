"""Dyadic refinement with independent restarts and retained rejected trials."""
import numpy as np


def refine(advance, initial, H, C, heat, duration, blocks, *, scales, observe,
           tolerance, levels, attempts):
    if type(blocks) is not int or blocks < 1 or type(levels) is not int or levels < 0:
        raise ValueError("positive blocks and nonnegative refinement levels required")
    if not 0 < tolerance < np.inf or not 0 < duration < np.inf:
        raise ValueError("positive duration and local temperature tolerance required")
    accepted = []

    def power(t):
        return scales[0]+(scales[1]-scales[0])*t/blocks

    def segment(x, a, b, level):
        row = dict(start_s=a*duration/blocks, end_s=b*duration/blocks, level=level,
                   accepted=False)
        attempts.append(row)
        try:
            histories = []
            for count in (2, 4):
                samples = []
                result, info = advance(x, H, C, heat, duration*(b-a)/blocks, count,
                                       scales=(power(a), power(b)),
                                       observe=lambda i, state: samples.append(state))
                histories.append(np.asarray(samples))
            difference = float(abs(histories[0]-histories[1][1::2]).max())
            if not np.isfinite(difference):
                raise ArithmeticError("nonfinite step difference")
            row["difference_K"] = difference
        except (RuntimeError, ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
        else:
            if difference <= tolerance:
                row.update(accepted=True, audit=info)
                accepted.append(info)
                for j, sample in enumerate(samples, start=1):
                    observe(a+(b-a)*j/4, sample)
                return result
        if level == levels:
            raise RuntimeError(f"refinement exhausted at {row['start_s']} s within leg")
        mid = (a+b)/2
        y = segment(x, a, mid, level+1)
        return segment(y, mid, b, level+1)

    current = initial
    for i in range(blocks):
        current = segment(current, i, i+1, 0)
    return current, dict(steps=4*len(accepted),
                         input_J=sum(r["input_J"] for r in accepted),
                         conduction_J=sum(r["conduction_J"] for r in accepted),
                         storage_J=sum(r["storage_J"] for r in accepted),
                         max_block_defect_J=max(r["max_nodal_defect_J"] for r in accepted))
