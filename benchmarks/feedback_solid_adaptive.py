"""Dyadic refinement with independent restarts and retained rejected trials."""
import numpy as np


def refine(advance, initial, H, C, heat, duration, blocks, *, scales, observe,
           tolerance, levels, attempts, event=None, event_step_s=None):
    """Optionally limit fine step spacing when either trial samples an event."""
    if (event is None) != (event_step_s is None) or (
            event is not None and (not callable(event) or not 0 < event_step_s < np.inf)):
        raise ValueError("provide event function and positive finite event_step_s together")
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
            split = False
            if event is not None:
                hits = []
                for history in histories:
                    values = [float(event(state)) for state in (x, *history)]
                    if not np.isfinite(values).all():
                        raise ValueError("nonfinite event")
                    hits.append(min(values) <= 0 <= max(values))
                spacing = duration*(b-a)/(4*blocks)
                split = any(hits) and spacing > event_step_s
                row.update(coarse_hit=hits[0], fine_hit=hits[1],
                           fine_step_s=spacing, event_split=split)
            if difference <= tolerance and not split:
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
